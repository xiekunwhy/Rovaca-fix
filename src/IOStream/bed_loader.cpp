#include "bed_loader.h"

#include <algorithm>
#include <cctype>
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>

static char* format_hts_region(const std::string& chrom, hts_pos_t one_based_start, hts_pos_t one_based_end)
{
    int needed = std::snprintf(nullptr, 0, "%s:%" PRId64 "-%" PRId64, chrom.c_str(),
                               static_cast<int64_t>(one_based_start), static_cast<int64_t>(one_based_end));
    if (needed < 0) {
        throw std::runtime_error("Failed to format BED region string");
    }
    char* buf = new char[static_cast<size_t>(needed) + 1];
    std::snprintf(buf, static_cast<size_t>(needed) + 1, "%s:%" PRId64 "-%" PRId64, chrom.c_str(),
                  static_cast<int64_t>(one_based_start), static_cast<int64_t>(one_based_end));
    return buf;
}

void BedLoader::load_all_bed_intervals(const std::string &path, const int padding, const contig_info_t& fasta_dict)
{
    std::ifstream ifs(path);
    if (!ifs.is_open()) {
        throw(std::runtime_error("Init bed file error."));
    }
    std::string line;
    all_intervals = init_bed_intervals();
    all_padded_intervals_ = init_bed_intervals();

    std::map<std::string, std::vector<std::pair<hts_pos_t, hts_pos_t>>> raw_per_contig;

    while (std::getline(ifs, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        size_t first_non_ws = line.find_first_not_of(" \t");
        if (first_non_ws == std::string::npos) continue;
        if (line[first_non_ws] == '#') continue;
        if (line.compare(first_non_ws, 5, "track") == 0 &&
            (line.size() == first_non_ws + 5 || std::isspace(static_cast<unsigned char>(line[first_non_ws + 5])))) {
            continue;
        }
        if (line.compare(first_non_ws, 7, "browser") == 0 &&
            (line.size() == first_non_ws + 7 || std::isspace(static_cast<unsigned char>(line[first_non_ws + 7])))) {
            continue;
        }

        std::istringstream iss(line);
        std::string contig;
        int64_t raw_start = 0;
        int64_t raw_end = 0;
        if (!(iss >> contig >> raw_start >> raw_end)) {
            throw(std::runtime_error("Malformed BED line: " + line));
        }

        if (!fasta_dict.dict.count(contig)) {
            throw(std::runtime_error("contig exists in bed, but cannot be found in fa: " + contig));
        }
        if (raw_start < 0 || raw_end < raw_start) {
            throw(std::runtime_error("Invalid BED coordinates in line: " + line));
        }
        if (raw_start == raw_end) {
            continue;  // 0-bp BED interval
        }

        const hts_pos_t contig_len = static_cast<hts_pos_t>(reference_dict_.dict.at(contig));
        hts_pos_t bed_start = std::max<hts_pos_t>(static_cast<hts_pos_t>(raw_start) - padding, 0);
        hts_pos_t bed_end = std::min<hts_pos_t>(static_cast<hts_pos_t>(raw_end) + padding, contig_len);
        if (bed_start >= bed_end) {
            continue;
        }
        raw_per_contig[contig].emplace_back(bed_start, bed_end);
    }
    ifs.close();

    // Emit contigs in reference dictionary order so multi-region BAM iterators stay in coordinate order.
    for (const auto &chrom : fasta_dict.key) {
        auto raw_it = raw_per_contig.find(chrom);
        if (raw_it == raw_per_contig.end() || raw_it->second.empty()) continue;

        auto &vec = raw_it->second;
        std::sort(vec.begin(), vec.end());

        p_bed_intervals bi = init_bed_intervals();
        for (const auto &iv : vec) {
            if (bi->n > 0 && iv.first <= bi->end[bi->n - 1]) {
                bi->end[bi->n - 1] = std::max(bi->end[bi->n - 1], iv.second);
                continue;
            }
            if (bi->n == bi->m) {
                bi->m = bi->m << 1;
                bi->start = (hts_pos_t *)realloc(bi->start, sizeof(hts_pos_t) * bi->m);
                bi->end = (hts_pos_t *)realloc(bi->end, sizeof(hts_pos_t) * bi->m);
                bi->regarry = (char **)realloc(bi->regarry, sizeof(char *) * bi->m);
                if (!bi->start || !bi->end || !bi->regarry) {
                    throw(std::runtime_error("realloc error"));
                }
            }
            bi->start[bi->n] = iv.first;
            bi->end[bi->n] = iv.second;
            bi->n++;
        }

        bed_lists.insert({chrom, bi});
        bed_key.emplace_back(chrom);

        if (bi->n + all_intervals->n > all_intervals->m) {
            all_intervals->m = bi->n + all_intervals->n;
            all_intervals->m = kroundup64(all_intervals->m);
            all_intervals->regarry = (char **)realloc(all_intervals->regarry, sizeof(char *) * all_intervals->m);
            if (all_intervals->regarry == nullptr) {
                throw(std::runtime_error("realloc error"));
            }
        }

        if (bi->n + all_padded_intervals_->n > all_padded_intervals_->m) {
            all_padded_intervals_->m = bi->n + all_padded_intervals_->n;
            all_padded_intervals_->m = kroundup64(all_padded_intervals_->m);
            all_padded_intervals_->regarry = (char **)realloc(all_padded_intervals_->regarry, sizeof(char *) * all_padded_intervals_->m);
            if (all_padded_intervals_->regarry == nullptr) {
                throw(std::runtime_error("realloc error"));
            }
        }

        const hts_pos_t contig_len = static_cast<hts_pos_t>(reference_dict_.dict.at(chrom));
        for (int i = 0; i < bi->n; i++) {
            hts_pos_t bed_start = bi->start[i];
            hts_pos_t bed_end = bi->end[i];
            // BED is 0-based half-open [bed_start, bed_end); htslib region strings are 1-based closed [bed_start + 1, bed_end].
            char *reg = format_hts_region(chrom, bed_start + 1, bed_end);
            bi->regarry[i] = reg;
            all_intervals->regarry[all_intervals->n] = reg;
            all_intervals->n++;

            hts_pos_t pad_start_1based = std::max<hts_pos_t>(1, bed_start + 1 - WES_PREPADDING);
            hts_pos_t pad_end_1based = std::min<hts_pos_t>(contig_len, bed_end + WES_PREPADDING);
            char *rg = format_hts_region(chrom, pad_start_1based, pad_end_1based);
            all_padded_intervals_->regarry[all_padded_intervals_->n] = rg;
            all_padded_intervals_->n++;
        }
    }
}

p_bed_intervals BedLoader::init_bed_intervals()
{
    p_bed_intervals intervals = (p_bed_intervals)calloc(1, sizeof(bed_intervals));
    intervals->n = 0;
    intervals->m = 1;
    intervals->start = (hts_pos_t *)calloc(intervals->m, sizeof(hts_pos_t));
    intervals->end = (hts_pos_t *)calloc(intervals->m, sizeof(hts_pos_t));
    intervals->regarry = (char **)calloc(intervals->m, sizeof(char *));
    return intervals;
}

void BedLoader::release_bed_intervals()
{
    for (auto &chr_intervals : bed_lists) {
        p_bed_intervals intervals = chr_intervals.second;
        if (intervals == nullptr) return;
        if (intervals->start != nullptr) free(intervals->start);
        if (intervals->end != nullptr) free(intervals->end);
        if (intervals->regarry != nullptr) free(intervals->regarry);
        free(intervals);
    }
    if (all_intervals != nullptr) {
        if (all_intervals->start != nullptr) free(all_intervals->start);
        if (all_intervals->end != nullptr) free(all_intervals->end);
        for (int i = 0; i < all_intervals->n; ++i) {
            delete[] all_intervals->regarry[i];
        }
        if (all_intervals->regarry != nullptr) free(all_intervals->regarry);
        free(all_intervals);
    }

    if (all_padded_intervals_ != nullptr) {
        if (all_padded_intervals_->start != nullptr) free(all_padded_intervals_->start);
        if (all_padded_intervals_->end != nullptr) free(all_padded_intervals_->end);
        for (int i = 0; i < all_padded_intervals_->n; ++i) {
            delete[] all_padded_intervals_->regarry[i];
        }
        if (all_padded_intervals_->regarry != nullptr) free(all_padded_intervals_->regarry);
        free(all_padded_intervals_);
    }
}