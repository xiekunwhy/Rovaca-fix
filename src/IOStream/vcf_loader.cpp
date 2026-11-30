#include "../rovaca_logger/rovaca_logger.h"
#include "vcf_loader.h"

constexpr uint32_t s_init_capacity = 1000;

void VcfLoader::VcfPool::initialization()
{
    static constexpr uint32_t s_init_capacity = 100000;
    data_.reserve(s_init_capacity);
}

void VcfLoader::VcfPool::terminalization()
{
    for (bcf1_t* b : data_) {
        bcf_clear(b);
        bcf_destroy(b);
    }
    data_.clear();
}

bool VcfLoader::VcfPool::push(bcf1_t* b)
{
    if (nullptr == b) {
        return false;
    }

    {
        std::lock_guard lock{push_mutex_};
        data_.push_back(b);
    }

    return true;
}

bool VcfLoader::VcfPool::pop(bcf1_t** b)
{
    {
        std::lock_guard lock{push_mutex_};
        if (!data_.empty()) {
            *b = data_.back();
            data_.pop_back();
            return true;
        }
    }

    bcf1_t* result = bcf_init();
    if (nullptr == result) {
        RovacaLogger::error("alloc bcf1_t error.");
        return false;
    }

    *b = result;
    return true;
}

void VcfLoader::initialization(const std::string& vcf_db, __attribute__((unused)) htsThreadPool* tp, contig_info_t* info)
{
    fd_ = bcf_open(vcf_db.c_str(), "r");
    if (nullptr == fd_) {
        RovacaLogger::error("open dbsnp file error: {}.", vcf_db);
        exit(-1);
    }

    hdr_ = bcf_hdr_read(fd_);
    if (nullptr == hdr_) {
        RovacaLogger::error("read dbsnp header error.");
        exit(-1);
    }

    // Load either .tbi or .csi tabix index automatically
    tbx_ = tbx_index_load2(vcf_db.c_str(), nullptr);
    if (nullptr == tbx_) {
        RovacaLogger::error("open dbsnp index (.tbi/.csi) error for: {}.", vcf_db);
        exit(-1);
    }

    pool_.initialization();

    ks_resize(&cache_line_, s_init_capacity);

    seqnames_ = tbx_seqnames(tbx_, &n_seqname_);
    for (int32_t i{0}; i < n_seqname_; ++i) {
        seqnames_set_.insert(std::string(seqnames_[i]));
    }

    if (info != nullptr && !seqnames_set_.empty()) {
        bool any_overlap = false;
        for (const auto& k : info->key) {
            if (seqnames_set_.count(k)) {
                any_overlap = true;
                break;
            }
        }
        if (!any_overlap) {
            RovacaLogger::warn("dbsnp file {} has no overlapping contig names with reference fasta", vcf_db);
        }
    }
}

void VcfLoader::terminalization()
{
    if (seqnames_) {
        free(seqnames_);
        seqnames_ = nullptr;
    }
    pool_.terminalization();
    ks_free(&cache_line_);
    if (tbx_) {
        tbx_destroy(tbx_);
        tbx_ = nullptr;
    }
    if (hdr_) {
        bcf_hdr_destroy(hdr_);
        hdr_ = nullptr;
    }
    if (fd_) {
        bcf_close(fd_);
        fd_ = nullptr;
    }
}

std::vector<bcf1_t*> VcfLoader::load_vcf(const char* chr, p_bed_intervals bed)
{
    if (!chr || !seqnames_set_.count(chr)) {
        return {};
    }
    const int tbx_tid = tbx_name2id(tbx_, chr);
    if (tbx_tid < 0) {
        return {};
    }

    std::vector<bcf1_t*> result;
    result.reserve(s_init_capacity);

    int32_t ret = 0;
    bcf1_t* b = nullptr;
    hts_itr_t* itr = nullptr;

    for (int i{0}; i < (nullptr == bed ? 1 : bed->n); ++i) {
        itr = (nullptr == bed ? tbx_itr_querys(tbx_, chr) : tbx_itr_queryi(tbx_, tbx_tid, bed->start[i], bed->end[i]));
        if (nullptr == itr) {
            continue;
        }

        while ((ret = tbx_itr_next(fd_, tbx_, itr, &cache_line_)) >= 0) {
            if (!pool_.pop(&b)) {
                RovacaLogger::error("pop bcf1_t error");
                exit(-1);
            }

            if ((ret = vcf_parse1(&cache_line_, hdr_, b)) < 0) {
                RovacaLogger::error("vcf_parse1 error: {}", chr);
                exit(-1);
            }

            result.push_back(b);
        }

        if (ret < -1) {
            RovacaLogger::error("error reading DB file: {}", chr);
            exit(-1);
        }

        bcf_itr_destroy(itr);
    }

    return result;
}
