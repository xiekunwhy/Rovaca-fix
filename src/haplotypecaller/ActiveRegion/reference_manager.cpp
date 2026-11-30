#include "reference_manager.h"

#include <algorithm>
#include <cstring>
#include <iostream>

#include "rovaca_logger.h"
void ReferenceManager::run()
{
    int tid = current_tid.load(std::memory_order_relaxed);
    while (tid < (int)contig.key.size() && !force_finish_) {
        std::unique_lock<std::mutex> lock(m_mutex_);
        while ((size_t)loaded_count >= prefetch_number && !force_finish_) {
            m_not_full_condition_.wait(lock);
        }
        if (force_finish_) {
            m_new_comming_condition_.notify_all();
            break;
        }
        const hts_pos_t contig_len = static_cast<hts_pos_t>(contig.idict[tid]);
        if (!bed_loader) {
            if (contig_len > 0) {
                char *raw_chr_bases = fasta_loader.fetch_target_seq(tid, 0, contig_len - 1);
                std::shared_ptr<char> chr_bases(raw_chr_bases, free);
                ref_vec[tid] = chr_bases;
            }
        }
        else {
            const std::vector<std::string> &keys = bed_loader->get_bed_keys();
            const std::string &chrom = contig.key[tid];
            if (std::find(keys.begin(), keys.end(), chrom) == keys.end()) {
                // skip chroms not in bed
            }
            else if (contig_len > 0) {
                const std::map<std::string, p_bed_intervals> &intervals = bed_loader->get_bed_intervals();
                p_bed_intervals bi = intervals.at(chrom);
                p_bed_intervals new_bi = BedLoader::init_bed_intervals();
                char *raw_chr_bases = (char *)malloc(sizeof(char) * static_cast<size_t>(contig_len));
                if (!raw_chr_bases) {
                    RovacaLogger::error("malloc failed for reference contig {}", chrom);
                    exit(EXIT_FAILURE);
                }
                std::memset(raw_chr_bases, 'N', static_cast<size_t>(contig_len));

                for (int i = 0; i < bi->n; i++) {
                    const hts_pos_t s = std::max<hts_pos_t>(0, bi->start[i] - padding);
                    const hts_pos_t e = std::min<hts_pos_t>(contig_len, bi->end[i] + padding);
                    if (s >= e) continue;
                    if (new_bi->n == 0) {
                        new_bi->start[0] = s;
                        new_bi->end[0] = e;
                        new_bi->n++;
                    }
                    else if (new_bi->end[new_bi->n - 1] >= s) {
                        new_bi->end[new_bi->n - 1] = std::max(new_bi->end[new_bi->n - 1], e);
                    }
                    else {
                        if (new_bi->n == new_bi->m) {
                            new_bi->m = new_bi->m << 1;
                            new_bi->start = (hts_pos_t *)realloc(new_bi->start, sizeof(hts_pos_t) * new_bi->m);
                            new_bi->end = (hts_pos_t *)realloc(new_bi->end, sizeof(hts_pos_t) * new_bi->m);
                        }
                        new_bi->start[new_bi->n] = s;
                        new_bi->end[new_bi->n] = e;
                        new_bi->n++;
                    }
                }
                for (int i = 0; i < new_bi->n; i++) {
                    if (new_bi->end[i] <= new_bi->start[i]) continue;
                    char *refbase = fasta_loader.fetch_target_seq(tid, new_bi->start[i], new_bi->end[i] - 1);
                    if (refbase) {
                        std::memcpy(raw_chr_bases + new_bi->start[i], refbase,
                                    static_cast<size_t>(new_bi->end[i] - new_bi->start[i]) * sizeof(char));
                        free(refbase);
                    }
                }
                std::shared_ptr<char> chr_bases(raw_chr_bases, free);
                ref_vec[tid] = chr_bases;
                free(new_bi->start);
                free(new_bi->end);
                free(new_bi->regarry);
                free(new_bi);
            }
        }
        if (ref_vec[tid]) {
            loaded_count++;
        }
        tid++;
        current_tid.store(tid, std::memory_order_release);
        m_new_comming_condition_.notify_all();
    }
    return;
}

std::shared_ptr<char> ReferenceManager::get(int tid, hts_pos_t &length)
{
    if (tid < 0 || tid >= static_cast<int>(contig.key.size())) {
        length = 0;
        return nullptr;
    }
    if (current_tid.load(std::memory_order_acquire) > tid) {
        length = static_cast<hts_pos_t>(contig.idict[tid]);
        return ref_vec[tid];
    }
    std::unique_lock<std::mutex> lock(m_mutex_);
    while (current_tid.load(std::memory_order_relaxed) <= tid && !force_finish_) {
        m_new_comming_condition_.wait(lock);
    }
    if (force_finish_ && current_tid.load(std::memory_order_relaxed) <= tid) {
        return nullptr;
    }
    length = static_cast<hts_pos_t>(contig.idict[tid]);
    return ref_vec[tid];
}
void ReferenceManager::pop()
{
    std::unique_lock<std::mutex> lock(m_mutex_);
    if (last_tid >= static_cast<int>(contig.key.size())) return;
    while (current_tid.load(std::memory_order_relaxed) <= last_tid && !force_finish_) {
        m_new_comming_condition_.wait(lock);
    }
    if (force_finish_ && current_tid.load(std::memory_order_relaxed) <= last_tid) return;
    if (ref_vec[last_tid]) {
        ref_vec[last_tid].reset();
        loaded_count--;
    }
    last_tid++;
    m_not_full_condition_.notify_one();
}

void ReferenceManager::assign_finish()
{
    std::unique_lock<std::mutex> lock(m_mutex_);
    force_finish_ = true;
    m_not_full_condition_.notify_one();
    m_new_comming_condition_.notify_all();
}
