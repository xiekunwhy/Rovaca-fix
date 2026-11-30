#include <chrono>
#include <cinttypes>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <malloc.h>
#include <map>
#include <sstream>
#include <string>
#include <unistd.h>
#include <unordered_map>

#include "common/utils/BlockingQueue.h"
#include "genotype/genotype_enum.h"
#include "genotype/genotype_macors.h"
#include "htslib/bgzf.h"
#include "htslib/hfile.h"
#include "htslib/hts.h"
#include "htslib/kstring.h"
#include "htslib/sam.h"
#include "htslib/vcf.h"
#include "rovaca_logger.h"
#include "writer.h"

namespace rovaca
{

#define BCF_CACHE_SIZE      (128 * 1024)
#define BCF_MAX_COUNT       (128)
#define ROVACA_HTS_CACHE_SIZE (64 * 1024 * 1024)

static inline bool is_non_variant(kstring_t *s)
{
    int32_t alt_pos = 4;
    const char *a = s->s;
    while (alt_pos--) {
        for (; *a != '\t'; ++a) {}
        ++a;
    }
    return *a == '<';
}

static inline size_t number_of_digits(int64_t n)
{
    size_t count = 0;
    do {
        n = n / 10;
        ++count;
    } while (n != 0);
    return count;
}

static void log_writer_mem_stats(size_t backlog_count, size_t spill_count)
{
    // 从 /proc 读取 RSS（对任何内存分配器都有效），加上 Writer 侧积压/落盘计数
    std::ifstream status("/proc/self/status");
    std::string line;
    long rss_kb = -1;
    while (std::getline(status, line)) {
        if (line.rfind("VmRSS:", 0) == 0) {
            rss_kb = std::atol(line.c_str() + 6);
            break;
        }
    }
    RovacaLogger::info("mem stats: rss={} MB, writer backlog={}, spilled={}", rss_kb >> 10, backlog_count, spill_count);
    // 定期把 arena 顶部空闲页归还 OS，缓解碎片化导致的 RSS 单调上涨
    malloc_trim(0);
}

Writer::Writer(bool index, int32_t compression_level, pHCArgs args, bam_hdr_t *bam_hdr, htsThreadPool *tp,
               BlockingQueue<pWriterTask> *result_queue)
    : index_(index)
    , compression_level_(compression_level)
    , args_{args}
    , bam_hdr_{bam_hdr}
    , hts_pool_{tp}
    , result_queue_{result_queue}
    , writetmp_{args->writetmp}
    , out_{}
    , last_id_back_{INVALID_INT}
    , merge_thread_{nullptr}
    , spill_pid_{static_cast<int64_t>(::getpid())}
    , ks_pool_{}
{}

Writer::~Writer()
{
    close_file();
}

std::string Writer::make_spill_filename(int32_t source_id) const
{
    return std::string(args_->output) + ".tmp." + std::to_string(spill_pid_) + "." + std::to_string(source_id);
}

void Writer::cleanup_spill_files()
{
    std::lock_guard<std::mutex> lock(spill_mutex_);
    for (const auto &fname : active_spill_files_) {
        std::remove(fname.c_str());
    }
    active_spill_files_.clear();
}

kstring_t *Writer::pop_bcf_cache()
{
    kstring_t *ret = ks_pool_.pop();
    if (nullptr == ret) {
        ret = new kstring_t{0, 0, nullptr};
        int32_t r = ks_resize(ret, BCF_CACHE_SIZE);
        CHECK_CONDITION_EXIT(r != 0, "error: ks_resize");
    }
    return ret;
}

void Writer::push_bcf_cache(kstring_t *s)
{
    ks_clear(s);
    ks_pool_.push(s);
}

bool Writer::start()
{
    if (!args_->output) {
        return false;
    }

    // 创建写出文件
    const char *mode = "w";
    if (is_gz_file(args_->output)) {
        const char *level_to_model[10]{"wz0", "wz1", "wz2", "wz3", "wz4", "wz5", "wz", "wz7", "wz8", "wz9"};
        mode = level_to_model[compression_level_];
        if (index_) {
            // TBI 单条 contig 上限 2^29 bp，超过则改用 CSI
            for (int32_t i = 0; i < bam_hdr_->n_targets; ++i) {
                if (sam_hdr_tid2len(bam_hdr_, i) >= (1LL << 29)) {
                    csi_ = true;
                    break;
                }
            }
            args_->idx_name = std::string(args_->output) + (csi_ ? ".csi" : ".tbi");
            if (csi_) {
                RovacaLogger::info("contig length exceeds the TBI limit (2^29 bp); building CSI index instead.");
            }
        }
    }
    else {
        index_ = false;  // 非 gz 不建立索引
    }
    out_.out_file = hts_open(args_->output, mode);
    if (!out_.out_file) {
        RovacaLogger::error("failed to open: {}", args_->output);
        exit(EXIT_FAILURE);
    }

    // 创建 初始化 header内容
    if (args_->reference_confidence_mode == ReferenceConfidenceMode::GVCF) {
        out_.hdr = init_gvcf_header(args_, bam_hdr_);
    }
    else if (args_->reference_confidence_mode == ReferenceConfidenceMode::NONE) {
        out_.hdr = init_vcf_header(args_, bam_hdr_);
    }
    else if (args_->reference_confidence_mode == ReferenceConfidenceMode::BP_RESOLUTION) {
        RovacaLogger::error("BP_RESOLUTION is not currently supported");
        exit(EXIT_FAILURE);
    }
    else {
        RovacaLogger::error("invalid ReferenceConfidenceMode/ERC type");
        exit(EXIT_FAILURE);
    }
    CHECK_CONDITION_EXIT(out_.hdr == nullptr, "can not create vcf header");

    merge_thread_ = new std::thread{&Writer::merge_task_thread_call, this};
    pthread_setname_np(merge_thread_->native_handle(), "Writer");

    return true;
}

void Writer::stop()
{
    {
        std::lock_guard<std::mutex> lock(lifecycle_mutex_);
        if (merge_thread_ != nullptr) {
            if (merge_thread_->joinable()) {
                merge_thread_->join();
            }
            delete merge_thread_;
            merge_thread_ = nullptr;
        }
    }

    kstring_t *s;
    while ((s = ks_pool_.pop()) != nullptr) {
        ks_free(s);
        delete s;
    }

    RovacaLogger::info("File writing completed.");
}

void Writer::merge_task_thread_call()
{
    pWriterTask task{nullptr};
    int32_t ret, expected_id = 0;

    hts_set_thread_pool(out_.out_file, hts_pool_);

    // 存储del后面特殊位点的cache
    ks_resize(&del_cache_, KS_CACHE_SIZE);

    kstring_t merge_ks{0, 0, nullptr};

    ret = bcf_hdr_write(out_.out_file, out_.hdr);
    CHECK_CONDITION_EXIT(ret != 0, "write header: {}", std::strerror(errno));

    if (!args_->idx_name.empty()) {
        ret = bcf_idx_init(out_.out_file, out_.hdr, csi_ ? 14 : 0, args_->idx_name.c_str());
        CHECK_CONDITION_EXIT(ret != 0, "failed to initialise index for current output");
    }

    std::unordered_map<int32_t, pWriterTask> discontinuous_result;
    discontinuous_result.reserve(256);

    // 只统计缓存在 discontinuous_result 中的乱序任务，作为积压量和落盘阈值
    size_t backlog_count = 0, spill_count = 0;
    auto last_mem_log = std::chrono::steady_clock::now();
    while (!abort_.load(std::memory_order_relaxed) && expected_id != last_id_back_.load(std::memory_order_acquire)) {
        if (std::chrono::steady_clock::now() - last_mem_log >= std::chrono::minutes(5)) {
            last_mem_log = std::chrono::steady_clock::now();
            log_writer_mem_stats(backlog_count, spill_count);
        }
        task = result_queue_->pop(1);
        if (nullptr == task) {
            continue;
        }
        task->save_file = false;
        if (task->source_id == expected_id) {
            if (nullptr != task->cache) {
                if (task->cache->l > 0) {
                    resolve_overrides_and_write_task(task);
                }
                push_bcf_cache(task->cache);
            }
            delete task;
            ++expected_id;
        }
        else {
            // 积压超过阈值时把结果文本落盘，仅保留元数据，避免个别复杂区域卡住时内存无界增长
            if (backlog_count >= BCF_MAX_COUNT && writetmp_ && nullptr != task->cache) {
                std::string tmp_name = make_spill_filename(task->source_id);
                {
                    std::lock_guard<std::mutex> lock(spill_mutex_);
                    active_spill_files_.insert(tmp_name);
                }
                std::ofstream tmp_file(tmp_name, std::ios::binary | std::ios::trunc);
                if (tmp_file.is_open()) {
                    tmp_file.write(task->cache->s, task->cache->l);
                    tmp_file.flush();
                }
                if (tmp_file.is_open() && tmp_file.good()) {
                    tmp_file.close();
                    task->save_file = true;
                    task->word_number = task->cache->l;
                    push_bcf_cache(task->cache);
                    task->cache = nullptr;
                    ++spill_count;
                    if (spill_count == 1 || spill_count % 512 == 0) {
                        RovacaLogger::info("Writer spill active: {} result(s) spilled so far (backlog={}).",
                                           spill_count, backlog_count);
                    }
                }
                else {
                    // 落盘失败则保留在内存中，保证结果不丢失
                    if (tmp_file.is_open()) tmp_file.close();
                    std::remove(tmp_name.c_str());
                    {
                        std::lock_guard<std::mutex> lock(spill_mutex_);
                        active_spill_files_.erase(tmp_name);
                    }
                    RovacaLogger::error("Can't write {} to disk, keep it in memory.", tmp_name);
                }
            }
            auto inserted = discontinuous_result.emplace(task->source_id, task);
            CHECK_CONDITION_EXIT(!inserted.second, "duplicate writer source_id {}", task->source_id);
            ++backlog_count;
        }

        auto next = discontinuous_result.find(expected_id);
        while (next != discontinuous_result.end()) {
            task = next->second;
            discontinuous_result.erase(next);
            if (nullptr != task->cache) {
                if (task->cache->l > 0) {
                    resolve_overrides_and_write_task(task);
                }
                push_bcf_cache(task->cache);
            }
            else if (task->save_file) {
                int32_t resize_ret = ks_resize(&merge_ks, task->word_number + 1);
                CHECK_CONDITION_EXIT(resize_ret != 0, "error: ks_resize");
                std::string tmp_name = make_spill_filename(task->source_id);
                std::ifstream tmp_file(tmp_name, std::ios::binary);
                CHECK_CONDITION_EXIT(!tmp_file.is_open(), "Can't read {} from disk.", tmp_name);
                tmp_file.read(merge_ks.s, task->word_number);
                CHECK_CONDITION_EXIT(tmp_file.gcount() != std::streamsize(task->word_number), "Truncated read from {}.",
                                     tmp_name);
                tmp_file.close();
                merge_ks.s[task->word_number] = '\0';
                merge_ks.l = task->word_number;
                task->cache = &merge_ks;
                resolve_overrides_and_write_task(task);
                std::remove(tmp_name.c_str());
                {
                    std::lock_guard<std::mutex> lock(spill_mutex_);
                    active_spill_files_.erase(tmp_name);
                }
                ks_clear(&merge_ks);
            }
            delete task;
            expected_id++;
            backlog_count--;
            next = discontinuous_result.find(expected_id);
        }
    }

    const bool aborted = abort_.load(std::memory_order_acquire);
    if (aborted) {
        for (auto &kv : discontinuous_result) {
            if (kv.second->cache != nullptr) {
                push_bcf_cache(kv.second->cache);
            }
            delete kv.second;
        }
        discontinuous_result.clear();
    }

    cleanup_spill_files();
    ks_free(&del_cache_);
    ks_free(&merge_ks);

    if (spill_count > 0 && !aborted) {
        RovacaLogger::info("Writer spilled {} out-of-order result(s) to temporary files.", spill_count);
    }

    if (!aborted && !args_->idx_name.empty()) {
        ret = bcf_idx_save(out_.out_file);
        CHECK_CONDITION_EXIT(ret != 0, "failed to build index");
    }
    ret = hts_close(out_.out_file);
    out_.out_file = nullptr;
    if (!aborted) {
        CHECK_CONDITION_EXIT(ret != 0, "failed to close output file");
    }
    else if (!args_->idx_name.empty()) {
        std::remove(args_->idx_name.c_str());
    }
    bcf_hdr_destroy(out_.hdr);
    out_.hdr = nullptr;
}

void Writer::close_file()
{
    std::lock_guard<std::mutex> lock(lifecycle_mutex_);
    if (merge_thread_ != nullptr) {
        abort_.store(true, std::memory_order_release);
        if (merge_thread_->joinable() && std::this_thread::get_id() != merge_thread_->get_id()) {
            merge_thread_->join();
            delete merge_thread_;
            merge_thread_ = nullptr;
        }
    }
    cleanup_spill_files();
    if (out_.out_file) {
        const bool aborted = abort_.load(std::memory_order_acquire);
        if (!aborted && !args_->idx_name.empty()) {
            int32_t idx_ret = bcf_idx_save(out_.out_file);
            CHECK_CONDITION_EXIT(idx_ret != 0, "failed to build index");
        }
        int32_t close_ret = hts_close(out_.out_file);
        out_.out_file = nullptr;
        if (!aborted) {
            CHECK_CONDITION_EXIT(close_ret != 0, "failed to close output file");
        }
        else if (!args_->idx_name.empty()) {
            std::remove(args_->idx_name.c_str());
        }
    }
    if (out_.hdr) {
        bcf_hdr_destroy(out_.hdr);
        out_.hdr = nullptr;
    }
    kstring_t *s;
    while ((s = ks_pool_.pop()) != nullptr) {
        ks_free(s);
        delete s;
    }
}

int32_t Writer::index_tid_for_push(int32_t tid, const char* contig_name)
{
    int32_t btid = hts_idx_tbi_name(out_.out_file->idx, tid, contig_name);
    CHECK_CONDITION_EXIT(btid == -1, "error: hts_idx_tbi_name");
    return btid;
}

bool Writer::check_deletion_variant(const std::shared_ptr<char> &ref, kstring_t *s, size_t *current_offset)
{
    char *c, *p, *i, *r, *q, *e, *o;
    bool punctured{false};
    int32_t tid;
    int64_t start, stop;
    kstring_t sub_str{0, 0, nullptr};
    size_t offset{0}, current_line_len, start_len;
    std::string contig_name;
    for (offset = 0; offset < s->l; offset += current_line_len) {
        current_line_len = 0;
        for (q = s->s + offset; *q != '\n'; ++q, ++current_line_len) {}
        current_line_len += 1;

        sub_str = {current_line_len, current_line_len, s->s + offset};

        // 变异位点，直接从此位置输出
        if (!is_non_variant(&sub_str)) {
            *current_offset = offset;
            break;
        }

        for (c = sub_str.s, q = c; *q != '\t'; ++q) {}  // chr
        contig_name.assign(c, static_cast<size_t>(q - c));
        tid = bcf_hdr_name2id(out_.hdr, contig_name.c_str());

        for (p = q + 1, q = p; *q != '\t'; ++q) {}  // pos
        start_len = static_cast<size_t>(q - p);
        start = std::strtoll(p, nullptr, 10);

        // start < next_available_start_成立时要看 end_key 是否大于 next_available_start_
        if (start < next_available_start_) {
            // 走到这里的必是非变异，stop取end_key
            for (i = q + 1, q = i; *q != '\t'; ++q) {}  // id
            for (r = q + 1, q = r; *q != '\t'; ++q) {}  // ref
            for (o = q + 1, q = o; *q != '\t'; ++q) {}  // alt
            for (o = q + 1, q = o; *q != '\t'; ++q) {}  // qual
            for (o = q + 1, q = o; *q != '\t'; ++q) {}  // filter
            for (e = q + 1, q = e; *q != '='; ++q) {}   // END=
            for (e = q + 1, q = e; *q != '\t' && *q != ';'; ++q) {}  // end
            stop = std::strtoll(e, nullptr, 10);
            if (stop < next_available_start_) {
                continue;  // 被del跨越
            }

            /*
            以下逻辑需要适配 pos ref 到 next_available_start_
            当 pos=999, next_available_start_为1000时, 多一个字符, 为了避免对原字符串更改, 此处需要特殊处理
            */

            r[0] = ref.get()[next_available_start_ - 1];
            const size_t new_digits = number_of_digits(next_available_start_);
            if (start_len == new_digits) {
                int32_t r_res = ks_resize(&del_cache_, start_len + 16);
                CHECK_CONDITION_EXIT(r_res != 0, "error: ks_resize del_cache_");
                std::snprintf(del_cache_.s, start_len + 16, "%" PRId64, next_available_start_);
                std::memcpy(p, del_cache_.s, start_len);
                *current_offset = offset;
                break;
            }
            else {
                del_cache_.l = current_line_len + new_digits - start_len;
                int32_t r_res = ks_resize(&del_cache_, del_cache_.l + 1);
                CHECK_CONDITION_EXIT(r_res != 0, "error: ks_resize del_cache_");

                size_t current_len = 0;
                size_t len = 0;
                for (char *cc = c; *cc != '\t'; ++cc, ++len) {}
                std::memcpy(del_cache_.s + current_len, c, len + 1);
                current_len = len + 1;
                int written = std::snprintf(del_cache_.s + current_len, new_digits + 2, "%" PRId64 "\t", next_available_start_);
                CHECK_CONDITION_EXIT(written != static_cast<int>(new_digits + 1), "resolve del overrides snprintf error");
                current_len += new_digits + 1;
                len = 0;
                for (char *ii = i; *ii != '\n'; ++ii, ++len) {}
                len += 1;
                std::memcpy(del_cache_.s + current_len, i, len);
                current_len += len;
                del_cache_.s[current_len] = '\0';
                CHECK_CONDITION_EXIT(current_len != del_cache_.l, "resolve del overrides error");
                if (out_.out_file->format.compression == bgzf) {
                    int32_t ret = int32_t(bgzf_write(out_.out_file->fp.bgzf, del_cache_.s, del_cache_.l));
                    CHECK_CONDITION_EXIT(size_t(ret) != del_cache_.l, "error: vcf_write_line");

                    if (index_) {
                        int32_t btid = index_tid_for_push(tid, contig_name.c_str());

                        ret = bgzf_idx_push(out_.out_file->fp.bgzf, out_.out_file->idx, btid, next_available_start_ - 1, stop,
                                            bgzf_tell(out_.out_file->fp.bgzf), 1);
                        CHECK_CONDITION_EXIT(ret != 0, "error: hts_idx_push");
                    }
                }
                else {
                    int32_t ret = int32_t(hwrite(out_.out_file->fp.hfile, del_cache_.s, del_cache_.l));
                    CHECK_CONDITION_EXIT(size_t(ret) != del_cache_.l, "error: vcf_write_line");
                }
                *current_offset = offset + current_line_len;
                break;
            }
        }
        else {
            *current_offset = offset;
            break;
        }
    }

    if (offset == s->l && 0 == *current_offset) {
        punctured = true;
    }

    return punctured;
}

void Writer::resolve_overrides_and_write_task(pWriterTask task)
{
    const char *q, *w;
    int32_t tid, btid, ret = 0;
    int64_t start, stop;
    bool punctured{false};
    size_t current_line_len, current_offset = 0;
    std::string contig_name;

    kstring_t *str = task->cache;
    kstring_t sub_str{0, 0, nullptr};

    bool gvcf_model = args_->emit_reference_confidence();

    if (gvcf_model) {
        if (pre_tid_ == task->tid) {
            if (pre_is_del_) {
                punctured = check_deletion_variant(task->ref, str, &current_offset);
            }

            pre_is_del_ = punctured ? pre_is_del_ : task->del_line_offset;
            next_available_start_ = punctured ? next_available_start_ : task->next_available_start;
        }
        else {
            pre_tid_ = task->tid;
            pre_is_del_ = task->del_line_offset;
            next_available_start_ = task->next_available_start;
        }
    }

    // gvcf 模式击穿不输出
    if (ROVACA_UNLIKELY(punctured)) {
        return;
    }

    if (out_.out_file->format.compression == bgzf) {
        while (current_offset < str->l) {
            current_line_len = 0;
            for (q = str->s + current_offset; *q != '\n'; ++q, ++current_line_len) {}
            current_line_len += 1;

            sub_str = {current_line_len, current_line_len, str->s + current_offset};

            ret = int32_t(bgzf_write(out_.out_file->fp.bgzf, sub_str.s, sub_str.l));
            CHECK_CONDITION_EXIT(size_t(ret) != sub_str.l, "error: vcf_write_line");

            if (index_) {
                // chr
                for (q = sub_str.s, w = q; *w != '\t'; ++w) {}
                contig_name.assign(q, static_cast<size_t>(w - q));
                tid = bcf_hdr_name2id(out_.hdr, contig_name.c_str());

                // pos
                for (q = w + 1, w = q; *w != '\t'; ++w) {}
                start = std::strtoll(q, nullptr, 10);

                // id
                for (q = w + 1, w = q; *w != '\t'; ++w) {}

                // ref
                for (q = w + 1, w = q; *w != '\t'; ++w) {}
                stop = start + int64_t(w - q);
                if (gvcf_model) {
                    // alt
                    for (q = w + 1, w = q; *w != '\t'; ++w) {}
                    // qual
                    for (q = w + 1, w = q; *w != '\t'; ++w) {}

                    // non_ref 位点
                    if (*q == '.') {
                        // filter
                        for (q = w + 1, w = q; *w != '\t'; ++w) {}
                        // info (END=...)
                        for (q = w + 5, w = q; *w != '\t' && *w != ';'; ++w) {}
                        stop = std::strtoll(q, nullptr, 10) + 1;
                    }
                }

                btid = index_tid_for_push(tid, contig_name.c_str());

                ret = bgzf_idx_push(out_.out_file->fp.bgzf, out_.out_file->idx, btid, start - 1, stop - 1,
                                    bgzf_tell(out_.out_file->fp.bgzf), 1);

                CHECK_CONDITION_EXIT(ret != 0, "error: hts_idx_push");
            }

            current_offset += current_line_len;
        }
    }
    else {
        ret = int32_t(hwrite(out_.out_file->fp.hfile, task->cache->s + current_offset, task->cache->l - current_offset));
        CHECK_CONDITION_EXIT(size_t(ret) != task->cache->l - current_offset, "error: vcf_write_line");
    }
}

bool Writer::is_gz_file(const char *filename)
{
    size_t len = strlen(filename);
    if (len < 3) {
        return false;
    }
    const char *suffix = filename + len - 3;
    return strcmp(suffix, ".gz") == 0;
}

std::string Writer::generate_gvcf_block_line(int32_t min_gq, int32_t max_gq)
{
    std::ostringstream oss;
    oss << "##GVCFBlock" << min_gq << "-" << max_gq << "=minGQ=" << min_gq << "(inclusive),maxGQ=" << max_gq << "(exclusive)";
    return oss.str();
}

std::string Writer::generate_contig_line(const char *chr_name, int64_t len)
{
    std::ostringstream oss;
    oss << "##contig=<ID=" << std::string(chr_name) << ",length=" << len << ">";
    return oss.str();
}

std::string Writer::generate_command_line(const char *tool_name, const char *command_line)
{
    CHECK_CONDITION_EXIT(nullptr == tool_name, "args->tool_name is nullptr");
    CHECK_CONDITION_EXIT(nullptr == command_line, "args->command_line is empty");
    std::ostringstream oss;
    oss << "##ROVACACommandLine=<ID=" << std::string(tool_name) << ",CommandLine=\"" << std::string(command_line) << "\">";
    return oss.str();
}

bcf_hdr_t *Writer::init_vcf_header(pHCArgs args, bam_hdr_t *bam_hdr)
{
    bcf_hdr_t *hdr = bcf_hdr_init("w");
    if (!hdr) {
        RovacaLogger::error("failed to init bcf header");
        exit(EXIT_FAILURE);
    }
    bcf_hdr_remove(hdr, BCF_HL_FLT, "PASS");

    int32_t ret;
    // clang-format off
    ret = bcf_hdr_append(hdr, "##ALT=<ID=*,Description=\"Represents allele(s) other than observed.\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: ALT=*");

    ret = bcf_hdr_append(hdr, "##FILTER=<ID=LowQual,Description=\"Low quality\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FILTER");

    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles in the order listed\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=AD");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth (reads with MQ=255 or with bad mates are filtered)\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=DP");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=GQ");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=GT");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=PGT,Number=1,Type=String,Description=\"Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=PGT");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=PID,Number=1,Type=String,Description=\"Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=PID");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=PL");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phasing set (typically the position of the first variant in the set)\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=PS");
    // clang-format on

    std::string command_line = generate_command_line(args->tool_name, args->command_line.c_str());
    ret = bcf_hdr_append(hdr, command_line.c_str());
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: ROVACACommandLine=%s", command_line.c_str());

    // clang-format off
    ret = bcf_hdr_append(hdr, "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each ALT allele, in the same order as listed\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=AC");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT allele, in the same order as listed\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=AF");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=AN");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description=\"Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=BaseQRankSum");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=DP");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"Phred-scaled p-value for exact test of excess heterozygosity\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=ExcessHet");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=FS,Number=1,Type=Float,Description=\"Phred-scaled p-value using Fisher's exact test to detect strand bias\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=FS");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=InbreedingCoeff,Number=1,Type=Float,Description=\"Inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=InbreedingCoeff");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=MLEAC");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=MLEAF,Number=A,Type=Float,Description=\"Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=MLEAF");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS Mapping Quality\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=MQ");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=MQRankSum,Number=1,Type=Float,Description=\"Z-score From Wilcoxon rank sum test of Alt vs. Ref read mapping qualities\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=MQRankSum");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=QD,Number=1,Type=Float,Description=\"Variant Confidence/Quality by Depth\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=QD");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description=\"Z-score from Wilcoxon rank sum test of Alt vs. Ref read position bias\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=ReadPosRankSum");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=SOR,Number=1,Type=Float,Description=\"Symmetric Odds Ratio of 2x2 contingency table to detect strand bias\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=SOR");
    // clang-format on

    generate_samples(hdr, bam_hdr, args->sample_name);
    generate_contig(hdr, bam_hdr);

    ret = bcf_hdr_append(hdr, "##source=HaplotypeCaller");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: source=HaplotypeCaller");

    return hdr;
}

bcf_hdr_t *Writer::init_gvcf_header(pHCArgs args, bam_hdr_t *bam_hdr)
{
    bcf_hdr_t *hdr = bcf_hdr_init("w");
    if (!hdr) {
        RovacaLogger::error("failed to init bcf header");
        exit(EXIT_FAILURE);
    }
    bcf_hdr_remove(hdr, BCF_HL_FLT, "PASS");

    int32_t ret;
    // clang-format off
    ret = bcf_hdr_append(hdr, "##ALT=<ID=*,Description=\"Represents allele(s) other than observed.\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: ALT=*");
    ret = bcf_hdr_append(hdr, "##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele not already represented at this location by REF and ALT\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: ALT");
    
    ret = bcf_hdr_append(hdr, "##FILTER=<ID=LowQual,Description=\"Low quality\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FILTER");

    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles in the order listed\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=AD");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth (reads with MQ=255 or with bad mates are filtered)\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=DP");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=GQ");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=GT");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP observed within the GVCF block\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=MIN_DP");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=PGT,Number=1,Type=String,Description=\"Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=PGT");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=PID,Number=1,Type=String,Description=\"Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=PID");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=PL");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phasing set (typically the position of the first variant in the set)\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=PS");
    ret = bcf_hdr_append(hdr, "##FORMAT=<ID=SB,Number=4,Type=Integer,Description=\"Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: FORMAT=SB");
    // clang-format on

    std::string command_line = generate_command_line(args->tool_name, args->command_line.c_str());
    ret = bcf_hdr_append(hdr, command_line.c_str());
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: ROVACACommandLine=%s", command_line.c_str());

    generate_gvcf_block(hdr, args);

    // clang-format off
    ret = bcf_hdr_append(hdr, "##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description=\"Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=BaseQRankSum");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=DP");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=END");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"Phred-scaled p-value for exact test of excess heterozygosity\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=ExcessHet");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=InbreedingCoeff,Number=1,Type=Float,Description=\"Inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=InbreedingCoeff");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=MLEAC");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=MLEAF,Number=A,Type=Float,Description=\"Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=MLEAF");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=MQRankSum,Number=1,Type=Float,Description=\"Z-score From Wilcoxon rank sum test of Alt vs. Ref read mapping qualities\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=MQRankSum");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description=\"Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation. Incompatible with deprecated RAW_MQ formulation.\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=RAW_MQandDP");
    ret = bcf_hdr_append(hdr, "##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description=\"Z-score from Wilcoxon rank sum test of Alt vs. Ref read position bias\">");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: INFO=ReadPosRankSum");
    // clang-format on

    generate_samples(hdr, bam_hdr, args->sample_name);
    generate_contig(hdr, bam_hdr);

    ret = bcf_hdr_append(hdr, "##source=HaplotypeCaller");
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: source=HaplotypeCaller");

    return hdr;
}

void Writer::generate_gvcf_block(bcf_hdr_t *hdr, pHCArgs args)
{
    int32_t pre = 0, ret;
    std::string block_line;
    for (int32_t b : args->gvcf_gq_bands) {
        if (b <= pre) continue;
        block_line = generate_gvcf_block_line(pre, b);
        ret = bcf_hdr_append(hdr, block_line.c_str());
        CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: GVCFBlock={}", block_line.c_str());
        pre = b;
    }
    if (pre <= MAX_GENOTYPE_QUAL) {
        block_line = generate_gvcf_block_line(pre, MAX_GENOTYPE_QUAL + 1);
        ret = bcf_hdr_append(hdr, block_line.c_str());
        CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: GVCFBlock={}", block_line.c_str());
    }
}

void Writer::generate_contig(bcf_hdr_t *hdr, bam_hdr_t *bam_hdr)
{
    int32_t ret;
    std::string contig_line;
    for (int32_t i = 0; i < bam_hdr->n_targets; ++i) {
        contig_line = generate_contig_line(bam_hdr->target_name[i], sam_hdr_tid2len(bam_hdr, i));
        ret = bcf_hdr_append(hdr, contig_line.c_str());
        CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_append: contig={}", contig_line.c_str());
    }
}

void Writer::generate_samples(bcf_hdr_t *hdr, bam_hdr_t *bam_hdr, const std::string& sample_name)
{
    std::string resolved_name = sample_name;
    kstring_t value{0, 0, nullptr};
    if (resolved_name.empty() && sam_hdr_find_tag_pos(bam_hdr, "RG", 0, "SM", &value) == 0 && value.l > 0) {
        resolved_name.assign(value.s, value.l);
    }
    else if (resolved_name.empty() && sam_hdr_find_tag_pos(bam_hdr, "RG", 0, "ID", &value) == 0 && value.l > 0) {
        resolved_name.assign(value.s, value.l);
    }
    if (resolved_name.empty()) resolved_name = "sample";
    ks_free(&value);
    int32_t ret = bcf_hdr_add_sample(hdr, resolved_name.c_str());
    CHECK_CONDITION_EXIT(ret != 0, "bcf_hdr_add_sample");
}

}  // namespace rovaca