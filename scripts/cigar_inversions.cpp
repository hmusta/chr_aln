// List the regions a CIGAR aligns with the query inverted.
//
// Usage:
//     cigar_inversions [--blocks] CIGAR [REF_NAME QRY_NAME]
//
// CIGAR is a text file whose first line is the CIGAR string; anything after
// the first line is ignored. REF_NAME and QRY_NAME default to "ref" and "qry".
//
// Besides the usual M, =, X, I and D, the CIGAR may carry the aligner's `i`
// operation. `Ni` consumes nothing itself: it reverse-complements the next N
// query bases in place, and the operations that follow consume that flipped
// window until all N bases are used up. Windows do not nest.
//
// For each inversion the aligned reference interval and the aligned query
// interval, in the query's original (forward) coordinates, are printed as
// samtools regions (1-based, closed) followed by their lengths:
//
//     REF_NAME:begin-end  QRY_NAME:begin-end  ref_len  qry_len
//
// By default an inversion is one region spanning from its first to its last
// aligned base, so indels inside it are included. With --blocks each maximal
// gapless run (consecutive M/=/X) is printed separately instead. Inversions
// with no aligned base at all (an inverted insertion) print nothing.

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct Region {
    int64_t ref_begin, ref_end; // 0-based, half-open
    int64_t qry_begin, qry_end; // 0-based, half-open, forward query coordinates
};

std::vector<Region> find_inversions(const std::string &cigar, bool blocks) {
    std::vector<Region> regions;

    int64_t r = 0, q = 0;
    int64_t num = 0;

    // active inversion window: query [inv_begin, inv_end) is flipped
    bool inverted = false;
    int64_t inv_begin = 0, inv_end = 0;

    // region under construction; `open` is cleared when a gap breaks a block
    bool open = false;
    Region cur{};

    auto flush = [&]() {
        if (open)
            regions.push_back(cur);
        open = false;
    };

    // extend the current region by an aligned run at flipped query position q
    auto add_aligned = [&](int64_t len) {
        // flipped offsets [q - inv_begin, q - inv_begin + len) read the
        // original query backwards from inv_end
        const int64_t qb = inv_end - (q - inv_begin) - len;
        const int64_t qe = inv_end - (q - inv_begin);
        if (!open) {
            cur = {r, r + len, qb, qe};
            open = true;
        } else {
            cur.ref_end = r + len;
            cur.qry_begin = qb;
        }
    };

    for (size_t i = 0; i < cigar.size(); ++i) {
        const char c = cigar[i];
        if (c >= '0' && c <= '9') {
            num = num * 10 + (c - '0');
            continue;
        }
        if (num == 0)
            throw std::runtime_error("operation without a length at offset " + std::to_string(i));

        int64_t len = num;
        num = 0;

        if (c == 'i') {
            if (inverted)
                throw std::runtime_error("nested inversion at query position " + std::to_string(q));
            inverted = true;
            inv_begin = q;
            inv_end = q + len;
            continue;
        }

        if (c != 'M' && c != '=' && c != 'X' && c != 'I' && c != 'D')
            throw std::runtime_error(std::string("unsupported CIGAR operation '") + c + "'");

        const bool consumes_q = c != 'D';
        const bool consumes_r = c != 'I';

        // an operation may not straddle the end of a window: the bases after
        // it read forward again, so process the two parts separately
        while (len > 0) {
            int64_t take = len;
            if (inverted && consumes_q)
                take = std::min(take, inv_end - q);

            if (inverted) {
                if (consumes_q && consumes_r) {
                    add_aligned(take);
                } else if (blocks) {
                    flush();
                }
            }

            if (consumes_q) q += take;
            if (consumes_r) r += take;
            len -= take;

            if (inverted && q == inv_end) {
                flush();
                inverted = false;
            }
        }
    }

    if (num != 0)
        throw std::runtime_error("trailing length without an operation");
    if (inverted)
        throw std::runtime_error("inversion window at query position " + std::to_string(inv_begin)
                                 + " is not fully consumed");

    return regions;
}

} // namespace

int main(int argc, char **argv) {
    std::vector<std::string> args(argv + 1, argv + argc);
    bool blocks = false;
    if (!args.empty() && args[0] == "--blocks") {
        blocks = true;
        args.erase(args.begin());
    }

    if (args.size() != 1 && args.size() != 3) {
        std::cerr << "Usage: " << argv[0] << " [--blocks] CIGAR [REF_NAME QRY_NAME]" << std::endl;
        return 1;
    }

    const std::string ref_name = args.size() == 3 ? args[1] : "ref";
    const std::string qry_name = args.size() == 3 ? args[2] : "qry";

    std::ifstream in(args[0]);
    if (!in) {
        std::cerr << "Cannot open " << args[0] << std::endl;
        return 1;
    }

    std::string cigar;
    std::getline(in, cigar);
    while (!cigar.empty() && (cigar.back() == '\r' || cigar.back() == ' ' || cigar.back() == '\t'))
        cigar.pop_back();

    try {
        for (const Region &reg : find_inversions(cigar, blocks)) {
            std::cout << ref_name << ":" << (reg.ref_begin + 1) << "-" << reg.ref_end << "\t"
                      << qry_name << ":" << (reg.qry_begin + 1) << "-" << reg.qry_end << "\t"
                      << (reg.ref_end - reg.ref_begin) << "\t"
                      << (reg.qry_end - reg.qry_begin) << "\n";
        }
    } catch (const std::exception &e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
