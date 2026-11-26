#pragma once

#include "helpers.hpp"

#include <algorithm>
#include <functional>
#include <iostream>
#include <istream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <cstdint>

inline std::pair<std::string, std::string> read_fasta(std::istream &fin) {
    std::string fasta;
    std::string line;
    std::string header_full;
    std::getline(fin, header_full);
    std::string header;
    {
        std::istringstream sin(header_full);
        sin >> header;
    }
    header = header.substr(1);
    while (fin >> line) {
        if (line[0] == '>')
            break;

        fasta += line;
    }

    std::transform(fasta.begin(), fasta.end(), fasta.begin(), sanitize_nuc);

    return std::make_pair(std::move(fasta), std::move(header));
}

inline std::vector<Ranges> read_mummer(std::istream &fin,
                                       const SeqIndex &target_idx,
                                       const std::string &theader,
                                       const std::string &query,
                                       const std::string &qheader,
                                       const std::string &query_rc,
                                       SOffset min_len) {
    std::string_view target = target_idx.seq;
    std::vector<Ranges> output;
    std::string line;
    size_t line_number = 0;

    bool qrc = false;
    while (std::getline(fin, line)) {
        ++line_number;

        // MUMmer output ends with a newline, so the last getline yields an
        // empty line; skip those rather than treating them as records
        if (line.find_first_not_of(" \t\r") == std::string::npos)
            continue;

        if (line[0] == '>') {
            auto rev_idx = line.rfind("Reverse");
            bool is_rev = (rev_idx != std::string::npos);
            assert(rev_idx == std::string::npos || rev_idx > 3);
            std::string_view query_header(line.c_str() + 2,
                                          !is_rev ? line.size() - 2 : rev_idx - 3);
            assert(query_header == theader || query_header == qheader);
            #ifdef NDEBUG
            std::ignore = theader;
            std::ignore = qheader;
            #endif
            if (is_rev)
                qrc = true;

            if (!is_rev && query_header == theader)
                throw std::runtime_error("ERROR: reference and query in the wrong order");

            continue;
        }

        auto add_mum = [&](SOffset rbegin, SOffset qbegin, SOffset len) {
            assert(rbegin > 0);
            assert(qbegin > 0);
            assert(target.size() >= static_cast<size_t>(rbegin));
            assert(query.size() >= static_cast<size_t>(qbegin));
            --rbegin;
            --qbegin;

            if (qrc) {
                // match is [query.size() - qbegin - 1, query.size() - qbegin - 1 + len) in query_rc
                // so [qbegin - len + 1, qbegin + 1) in query
                assert(qbegin + 1 >= len);
                qbegin -= len - 1;
            }

            Offset rend = rbegin + len;
            Offset qend = qbegin + len;

            assert(static_cast<size_t>(rbegin) < target.size());
            assert(rend <= target.size());
            assert(static_cast<size_t>(qbegin) < query.size());
            assert(qend <= query.size());

            Ranges range(rbegin, rend, false, qbegin, qend, qrc);
            assert(range.check_equal(target, query, query_rc));
            std::string_view target_w = range.get_seq_from_target(target);
            // std::string target_w_rc = reverse_complement(target_w);
            // range.set_entropy(target_w);
            range.entropy = target_idx.get_entropy(target_w);
            #ifdef NDEBUG
            std::ignore = query;
            std::ignore = query_rc;
            #endif

            if (len < min_len) {
                std::cerr << "WARNING: removing short match:\t"
                          << range
                          << std::endl;
                return;
            }

            output.emplace_back(std::move(range));
        };

        // Read into signed values so that a negative field is rejected rather
        // than wrapping to a huge unsigned one, which parses "successfully".
        std::istringstream sin(line);
        SOffset rbegin = 0;
        SOffset qbegin = 0;
        SOffset len = 0;

        if (!(sin >> rbegin >> qbegin >> len)) {
            throw std::runtime_error("malformed MUM on line "
                                     + std::to_string(line_number) + ": " + line);
        }

        if (rbegin <= 0 || qbegin <= 0 || len <= 0) {
            throw std::runtime_error("MUM coordinates must be positive on line "
                                     + std::to_string(line_number) + ": " + line);
        }

        add_mum(rbegin, qbegin, len);
    }

    return output;
}