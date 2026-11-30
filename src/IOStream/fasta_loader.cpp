#include "fasta_loader.h"

#include <unistd.h>

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <ostream>
#include <sstream>

#include "../rovaca_logger/rovaca_logger.h"

FastaLoader::FastaLoader(const std::string& path)
    : fai(nullptr)
{
    fai = fai_load(path.c_str());
    if (!fai) {
        RovacaLogger::error("failed to open fasta index for {}", path);
        exit(EXIT_FAILURE);
    }
}

FastaLoader::~FastaLoader()
{
    if (fai) fai_destroy(fai);
}

std::vector<char*> FastaLoader::fetch_target_seq(const char* chr_name, const hts_pos_t* start, const hts_pos_t* end, int n)
{
    hts_pos_t len = 0;
    std::vector<char*> ret;
    for (int i = 0; i < n; ++i) {
        char* ref_bases = faidx_fetch_seq64(fai, chr_name, *(start + i), *(end + i), &len);
        if (!ref_bases) {
            RovacaLogger::error("fetch ref seq failed: {}:{}-{}", chr_name ? chr_name : "null", *(start + i), *(end + i));
            exit(EXIT_FAILURE);
        }
        for (hts_pos_t j = 0; j < len; j++) {
            ref_bases[j] = seq_nt16_str_refine[seq_nt16_table[static_cast<uint8_t>(ref_bases[j])]];
        }
        ret.emplace_back(ref_bases);
    }
    return ret;
}

char* FastaLoader::fetch_target_seq(const char* chr_name, hts_pos_t p_beg_i, hts_pos_t p_end_i)
{
    hts_pos_t len = 0;
    char* ref_bases = faidx_fetch_seq64(fai, chr_name, p_beg_i, p_end_i, &len);
    if (!ref_bases) {
        RovacaLogger::error("fetch ref seq failed: {}:{}-{}", chr_name ? chr_name : "null", p_beg_i, p_end_i);
        exit(EXIT_FAILURE);
    }
    for (hts_pos_t i = 0; i < len; i++) {
        ref_bases[i] = seq_nt16_str_refine[seq_nt16_table[static_cast<uint8_t>(ref_bases[i])]];
    }
    return ref_bases;
}

char* FastaLoader::fetch_target_seq(int tid, hts_pos_t p_beg_i, hts_pos_t p_end_i)
{
    const char* chrom_name = faidx_iseq(fai, tid);
    return fetch_target_seq(chrom_name, p_beg_i, p_end_i);
}

char* FastaLoader::fetch_chr_seq(int tid)
{
    const char* chrom_name = faidx_iseq(fai, tid);
    return fetch_chr_seq(chrom_name);
}

char* FastaLoader::fetch_chr_seq(const char* chr_name)
{
    hts_pos_t len = 0;
    hts_pos_t target_len = faidx_seq_len64(fai, chr_name);
    if (target_len <= 0) {
        RovacaLogger::error("invalid fasta contig length for {}", chr_name ? chr_name : "null");
        exit(EXIT_FAILURE);
    }
    char* ref_bases = faidx_fetch_seq64(fai, chr_name, 0, target_len - 1, &len);
    if (!ref_bases) {
        RovacaLogger::error("fetch ref seq failed: {}", chr_name ? chr_name : "null");
        exit(EXIT_FAILURE);
    }
    for (hts_pos_t i = 0; i < len; i++) {
        ref_bases[i] = seq_nt16_str_refine[seq_nt16_table[static_cast<uint8_t>(ref_bases[i])]];
    }
    return ref_bases;
}

void FastaLoader::get_fasta_dict(const std::string& fasa_path, contig_info_t* contig)
{
    std::string fai_path = fasa_path + ".fai";

    std::ifstream ifs(fai_path);
    if (!ifs.is_open()) {
        // Attempt to build or load fai first if missing
        faidx_t* tmp_fai = fai_load(fasa_path.c_str());
        if (tmp_fai) fai_destroy(tmp_fai);
        ifs.open(fai_path);
    }
    if (!ifs.is_open()) {
        RovacaLogger::error("failed to open fasta index file: {}", fai_path);
        return;
    }

    contig->dict.clear();
    contig->key.clear();
    contig->idict.clear();

    std::string line;
    int i = 0;
    while (std::getline(ifs, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        std::istringstream iss(line);
        std::string contig_name;
        uint64_t chr_len = 0;
        if (!(iss >> contig_name >> chr_len)) continue;
        contig->dict.insert({contig_name, chr_len});
        contig->key.emplace_back(contig_name);
        contig->idict[i] = chr_len;
        i++;
    }
    ifs.close();
}
