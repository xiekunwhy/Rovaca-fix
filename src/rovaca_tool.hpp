#ifndef ROVACA_PLUGIN_H
#define ROVACA_PLUGIN_H

#include <algorithm>
#include <cstring>
#include <functional>
#include <memory>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "bam_loader.h"
#include "bed_loader.h"
#include "downsampler_hc.h"
#include "fasta_loader.h"
#include "rovaca_tool_args.h"
#include "reads_filter_hc.h"
#include "reads_stream.h"
#include "transformer.h"

using UniqueStream = std::unique_ptr<ReadStream>;
using RGHashMap = std::unordered_map<std::string, std::string>;
class RovacaTool
{
public:
    RovacaTool();
    virtual ~RovacaTool();
    virtual void do_work() = 0;
    virtual void clear_and_exit() = 0;
    bool initialize_args(int argc, char *argv[]);
    void run();

private:
    bool start_up();
    bool initialize_stream_pool();
    bool initialize_bam();
    bool initialize_regions();
    bool initialize_reference();
    bool matched_reference();
    virtual const UniqueStream &custom_streamer() = 0;
    const UniqueStream &make_streamer();

public:
    std::unique_ptr<RovacaToolArgs> rovaca_args_;
    std::unique_ptr<htsThreadPool> stream_pool_;
    std::unique_ptr<BamLoader> bam_loader_;
    std::unique_ptr<BedLoader> bed_loader_;
    UniqueStream streamer_;
    std::unique_ptr<HCReadFilter> filter_;
    std::unique_ptr<Transformer> transformer_;
    std::unique_ptr<Downsampler> downsampler_;
    std::map<std::string, p_bed_intervals> bed_intervals_;
    p_bed_intervals all_intervals_;
    p_bed_intervals all_padded_intervals_;
    std::vector<std::pair<std::string, int64_t>> bam_contigs_;
    std::vector<RGHashMap> read_group_map_;
    std::vector<std::string> chr_list_;
    std::vector<bam_hdr_t *> bam_headers_;
    std::vector<std::string> samplelist_;
    std::vector<std::string> read_group_id_;
    std::unordered_map<std::string, std::string> rg_id_to_pu_;
    contig_info_t fast_dict_;
    bam_hdr_t *merged_header_;
    bool wes_;
    const char *user_interval_;
    std::string read_path_;
    std::string interval_path_;
    std::string reference_path_;
    bool apply_filter_;
    bool apply_transformer_;
    bool apply_downsampler_;
    uint32_t downsample_threshold_;
    uint32_t min_base_quality_;
    uint32_t interval_padding_;
};
inline RovacaTool::RovacaTool()
    : rovaca_args_(nullptr)
    , stream_pool_(nullptr)
    , bam_loader_(nullptr)
    , bed_loader_(nullptr)
    , streamer_(nullptr)
    , filter_(nullptr)
    , transformer_(nullptr)
    , downsampler_(nullptr)
    , bed_intervals_({})
    , all_intervals_(nullptr)
    , all_padded_intervals_(nullptr)
    , bam_contigs_({})
    , chr_list_({})
    , bam_headers_({})
    , samplelist_({})
    , read_group_id_({})
    , rg_id_to_pu_({})
    , fast_dict_({})
    , merged_header_(nullptr)
    , wes_(false)
    , user_interval_(nullptr)
    , read_path_("")
    , interval_path_("")
    , reference_path_("")
    , apply_filter_(true)
    , apply_transformer_(true)
    , apply_downsampler_(true)
    , downsample_threshold_(0)
    , min_base_quality_(0)
    , interval_padding_(0)
{}

inline RovacaTool::~RovacaTool()
{
    bam_loader_.reset();
    filter_.reset();
    if (stream_pool_ && stream_pool_->pool) {
        hts_tpool_destroy(stream_pool_->pool);
        stream_pool_->pool = nullptr;
    }
    if (rovaca_args_) {
        RovacaLogger::info("Rovaca-{} completed.", rovaca_args_->tool());
    }
}

inline bool RovacaTool::initialize_args(int argc, char *argv[])
{
    rovaca_args_ = std::make_unique<RovacaToolArgs>(argc, argv);
    return rovaca_args_->valid_check();
}

inline bool RovacaTool::start_up()
{
    interval_path_ = rovaca_args_->bed_path();
    interval_padding_ = rovaca_args_->interval_padding();
    wes_ = !interval_path_.empty();

    if (!initialize_stream_pool()) {
        RovacaLogger::error("failed to initialize stream pool");
        return false;
    }
    if (!initialize_bam()) {
        RovacaLogger::error("failed to initialize bam file");
        return false;
    }
    if (!initialize_reference()) {
        RovacaLogger::error("failed to initialize fasta file");
        return false;
    }
    if (!matched_reference()) {
        RovacaLogger::error("unmatched bam and reference");
        return false;
    }
    // Reference must be initialized before Bed.
    if (!initialize_regions()) {
        RovacaLogger::error("failed to initialize bed file");
        return false;
    }
    const auto &streamer = make_streamer();
    return streamer != nullptr;
}

inline void RovacaTool::run()
{
    if (start_up()) {
        do_work();
    }
}

inline bool RovacaTool::initialize_stream_pool()
{
    const uint32_t wes_stream_pool_size = 4;
    wes_ = !interval_path_.empty();
    stream_pool_ = std::make_unique<htsThreadPool>();
    stream_pool_->pool = hts_tpool_init(wes_ ? wes_stream_pool_size : rovaca_args_->stream_pool_size());
    stream_pool_->qsize = 0;
    return stream_pool_->pool != nullptr;
}

inline bool RovacaTool::initialize_bam()
{
    const auto &bam_files = rovaca_args_->bam_path();
    if (bam_files.empty()) {
        return false;
    }
    read_path_ = bam_files[0];
    std::vector<const char *> bam_cstrs;
    bam_cstrs.reserve(bam_files.size());
    for (const auto &p : bam_files) {
        bam_cstrs.push_back(p.c_str());
    }
    bam_loader_ = std::make_unique<BamLoader>(bam_cstrs, stream_pool_.get(), wes_);
    bam_headers_ = bam_loader_->get_sam_hdr();
    if (bam_headers_.empty() || bam_headers_[0] == nullptr) {
        return false;
    }
    merged_header_ = bam_headers_[0];
    auto hdr = merged_header_;
    for (int i = 0; i < hdr->n_targets; ++i) {
        std::string chr_name = *(hdr->target_name + i);
        int64_t chr_len = sam_hdr_tid2len(hdr, i);
        bam_contigs_.push_back({chr_name, chr_len});
    }
    // Verify multi-BAM headers share identical contig dictionaries
    for (size_t f = 1; f < bam_headers_.size(); ++f) {
        bam_hdr_t *fhdr = bam_headers_[f];
        if (!fhdr || fhdr->n_targets != hdr->n_targets) {
            RovacaLogger::error("input BAM/CRAM files have incompatible contig headers ({} vs {})", read_path_, bam_files[f]);
            return false;
        }
        for (int i = 0; i < hdr->n_targets; ++i) {
            if (std::strcmp(fhdr->target_name[i], hdr->target_name[i]) != 0 ||
                sam_hdr_tid2len(fhdr, i) != sam_hdr_tid2len(hdr, i)) {
                RovacaLogger::error("input BAM/CRAM files have mismatched contig {} ({} vs {})", hdr->target_name[i], read_path_,
                                    bam_files[f]);
                return false;
            }
        }
    }

    kstring_t rg_value{0, 0, nullptr};
    std::vector<std::string> sm_samples;
    std::vector<std::string> id_fallbacks;
    for (bam_hdr_t *cur_hdr : bam_headers_) {
        const int rg_count = sam_hdr_count_lines(cur_hdr, "RG");
        for (int i = 0; i < rg_count; ++i) {
            RGHashMap read_group;
            std::string id;
            if (sam_hdr_find_tag_pos(cur_hdr, "RG", i, "ID", &rg_value) == 0 && rg_value.l > 0) {
                id.assign(rg_value.s, rg_value.l);
                read_group["ID"] = id;
                if (std::find(read_group_id_.begin(), read_group_id_.end(), id) == read_group_id_.end()) {
                    read_group_id_.push_back(id);
                }
            }
            if (sam_hdr_find_tag_pos(cur_hdr, "RG", i, "PU", &rg_value) == 0 && rg_value.l > 0) {
                std::string pu(rg_value.s, rg_value.l);
                read_group["PU"] = pu;
                if (!id.empty()) {
                    rg_id_to_pu_[id] = pu;
                }
            }
            if (sam_hdr_find_tag_pos(cur_hdr, "RG", i, "SM", &rg_value) == 0 && rg_value.l > 0) {
                std::string sample(rg_value.s, rg_value.l);
                read_group["SM"] = sample;
                if (std::find(sm_samples.begin(), sm_samples.end(), sample) == sm_samples.end()) {
                    sm_samples.push_back(std::move(sample));
                }
            }
            else if (!id.empty() && std::find(id_fallbacks.begin(), id_fallbacks.end(), id) == id_fallbacks.end()) {
                id_fallbacks.push_back(id);
            }
            read_group_map_.emplace_back(std::move(read_group));
        }
    }
    ks_free(&rg_value);

    if (!rovaca_args_->sample_name().empty()) {
        samplelist_.assign(1, rovaca_args_->sample_name());
    }
    else if (!sm_samples.empty()) {
        if (sm_samples.size() > 1) {
            RovacaLogger::error("multiple samples (@RG/SM) detected in input BAM(s); HaplotypeCaller operates on a single sample "
                                "(pass --sample-name to override)");
            return false;
        }
        samplelist_ = std::move(sm_samples);
    }
    else if (!id_fallbacks.empty()) {
        samplelist_.assign(1, id_fallbacks.front());
        RovacaLogger::warn("no SM tag found in @RG header; using @RG/ID '{}' as sample name", samplelist_.front());
    }
    else {
        std::string fallback = read_path_;
        const size_t slash = fallback.find_last_of("/\\");
        if (slash != std::string::npos) fallback = fallback.substr(slash + 1);
        for (const char* extension : {".cram", ".bam", ".sam"}) {
            const size_t length = std::strlen(extension);
            if (fallback.size() > length && fallback.compare(fallback.size() - length, length, extension) == 0) {
                fallback.resize(fallback.size() - length);
                break;
            }
        }
        if (fallback.empty()) fallback = "sample";
        samplelist_.push_back(fallback);
        RovacaLogger::warn("no SM tag found in BAM header; using sample name '{}'", fallback);
    }
    return !(bam_loader_ == nullptr || merged_header_ == nullptr);
}

inline bool RovacaTool::initialize_regions()
{
    interval_path_ = rovaca_args_->bed_path();
    interval_padding_ = rovaca_args_->interval_padding();
    wes_ = !interval_path_.empty();
    bed_loader_ = wes_ ? std::make_unique<BedLoader>(interval_path_, interval_padding_, fast_dict_) : nullptr;
    if (bed_loader_) {
        bed_intervals_ = bed_loader_->get_bed_intervals();
        chr_list_ = bed_loader_->get_bed_keys();
        all_intervals_ = bed_loader_->get_all_intervals();
        all_padded_intervals_ = bed_loader_->get_all_padded_intervals();
    }
    else {
        chr_list_ = fast_dict_.key;
    }
    bool ret = true;
    // check whether -L interval beyond chrome length.
    for (const auto &pair : bed_intervals_) {
        const std::string &chr = pair.first;
        p_bed_intervals intervals = pair.second;
        int32_t tid = sam_hdr_name2tid(merged_header_, chr.c_str());
        if (tid < 0) {
            RovacaLogger::error("contig {} in interval file does not exist in BAM header", chr);
            ret = false;
            continue;
        }
        int64_t ref_len = static_cast<int64_t>(fast_dict_.idict[tid]);
        for (int i = 0; i < intervals->n; ++i) {
            int64_t interval_len = intervals->end[i] - intervals->start[i];

            if (intervals->start[i] < 0 || interval_len < 0) {
                RovacaLogger::error("interval {} get a negative length", intervals->regarry[i]);
                ret = false;
            }
            if (intervals->end[i] > ref_len || interval_len > ref_len) {
                RovacaLogger::error("interval {} is beyond ref length {}", intervals->regarry[i], ref_len);
                ret = false;
            }
        }
    }
    return (wes_ ? ret : (!chr_list_.empty() && ret));
}

inline bool RovacaTool::initialize_reference()
{
    reference_path_ = rovaca_args_->reference_path();
    FastaLoader::get_fasta_dict(reference_path_, &fast_dict_);
    bam_loader_->set_reference_fai(reference_path_.c_str());
    return !(fast_dict_.dict.empty() || fast_dict_.key.empty());
}

inline bool RovacaTool::matched_reference()
{
    if (bam_contigs_.size() != fast_dict_.dict.size()) {
        return false;
    }
    for (size_t i = 0; i < bam_contigs_.size(); ++i) {
        if (bam_contigs_[i].first != fast_dict_.key[i] ||
            bam_contigs_[i].second != static_cast<int64_t>(fast_dict_.dict[fast_dict_.key[i]])) {
            return false;
        }
    }
    return true;
}

// set_target() supports two modes: complete WES reading and specified chromosome/region reading. WGS does not need to be set.
inline const UniqueStream &RovacaTool::make_streamer()
{
    downsample_threshold_ = rovaca_args_->max_reads_depth();
    apply_downsampler_ = downsample_threshold_ != 0;
    apply_transformer_ = !rovaca_args_->recal_table().empty();
    streamer_ = std::make_unique<ReadStream>(bam_loader_.get());

    user_interval_ = rovaca_args_->target_span();
    const auto &streamer = custom_streamer();
    if (user_interval_ && !wes_) streamer->set_target(user_interval_);
    if (wes_) streamer->set_target(all_padded_intervals_);
    return streamer;
}

class RovacaToolRegister
{
public:
    using Creator = std::function<std::unique_ptr<RovacaTool>()>;
    static RovacaToolRegister &instance()
    {
        static RovacaToolRegister instance;
        return instance;
    }

    bool register_tool(const std::string &tool_name, Creator creator)
    {
        creators[tool_name] = std::move(creator);
        return !creators.empty();
    }

    std::unique_ptr<RovacaTool> creat_tool(const std::string &tool_name)
    {
        const auto &it = creators.find(tool_name);
        if (it != creators.end()) {
            RovacaLogger::info("Rovaca-{} launched", tool_name);
            return it->second();
        }
        return nullptr;
    }

    int supported_tools()
    {
        std::string all_tools;
        for (const auto &it : creators) {
            all_tools.append(it.first).append(",");
        }
        if (!all_tools.empty()) {
            all_tools.pop_back();
        }
        RovacaLogger::info("supported tools: {}", all_tools);

        return 0;
    }

private:
    RovacaToolRegister() = default;
    std::map<std::string, Creator> creators;
};

#endif  // Rovaca_PLUGIN_H