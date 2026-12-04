#pragma once

#include <algorithm>
#include <limits>
#include <utility>
#include <vector>

#include <cstddef>
#include <cstdint>

// Leaves of a MaxTree or of a MaxTree2D that are looked up together, with the one of
// them that has the highest value. for_each_best() keeps these in a heap.
template <typename Score>
struct TreeRange {
    Score value;
    size_t leaf;
    size_t begin;
    size_t end;

    // for MaxTree2D, the block that it is in
    size_t level = 0;
    size_t block = 0;

    bool operator<(const TreeRange &other) const { return value < other.value; }
};

// Leaves that each get a value, and the highest value among the ones from one leaf to
// before another
template <typename Score>
struct MaxTree {
    static constexpr size_t none = std::numeric_limits<size_t>::max();

    // the highest value among the leaves below each node and the leaf that has it
    std::vector<std::pair<Score, size_t>> nodes;
    size_t base = 1;

    explicit MaxTree(size_t num_leaves) {
        while (base < num_leaves) {
            base *= 2;
        }

        nodes.assign(2 * base, { std::numeric_limits<Score>::lowest(), none });
    }

    void set(size_t leaf, Score value) {
        size_t node = base + leaf;
        nodes[node] = { value, leaf };
        for (node /= 2; node; node /= 2) {
            nodes[node] = std::max(nodes[2 * node], nodes[2 * node + 1]);
        }
    }

    // the highest value from the leaf begin to before the leaf end, and its leaf,
    // which is none if none of them was set
    std::pair<Score, size_t> get(size_t begin, size_t end) const {
        std::pair<Score, size_t> best(std::numeric_limits<Score>::lowest(), none);
        for (begin += base, end += base; begin < end; begin /= 2, end /= 2) {
            if (begin & 1)
                best = std::max(best, nodes[begin++]);

            if (end & 1)
                best = std::max(best, nodes[--end]);
        }

        return best;
    }

    // Calls callback with the leaf and the value of each of the leaves from begin to
    // before end that were set, the one with the highest value first, until it returns
    // false. ranges is what it works with
    template <typename Callback>
    void for_each_best(size_t begin, size_t end, std::vector<TreeRange<Score>> &ranges,
                       const Callback &callback) const {
        auto push = [&](size_t range_begin, size_t range_end) {
            if (range_begin >= range_end)
                return;

            auto [value, leaf] = get(range_begin, range_end);
            if (leaf == none)
                return;

            ranges.push_back({ value, leaf, range_begin, range_end });
            std::push_heap(ranges.begin(), ranges.end());
        };

        ranges.clear();
        push(begin, end);
        while (!ranges.empty()) {
            std::pop_heap(ranges.begin(), ranges.end());
            TreeRange<Score> best = ranges.back();
            ranges.pop_back();
            if (!callback(best.leaf, best.value))
                return;

            push(best.begin, best.leaf);
            push(best.leaf + 1, best.end);
        }
    }
};

// The same, for lookups among the leaves that are before a given leaf and that are
// also before a given rank in a second order. For each power of two, the ranks are
// split into blocks of that many, and each block has the leaves of its ranks in
// their own order with a tree as in MaxTree. A lookup among the first ranks is one
// among the first leaves of one block for each bit of how many ranks there are.
// Leaf is the type that the leaves are numbered with. There are fewer leaves than its
// highest value, and there is one number of that type for each leaf for each power of
// two up to how many leaves there are, and twice as many for the nodes.
template <typename Score, typename Leaf = uint32_t>
struct MaxTree2D {
    static constexpr Leaf none = std::numeric_limits<Leaf>::max();

    // the value of each leaf
    std::vector<Score> values;

    // for each block size, the leaves of each block in their order, and for each
    // node of each block's tree the leaf with the highest value below it. The
    // nodes of the block that begins at the rank r are the ones from 2 * r
    std::vector<std::vector<Leaf>> leaves;
    std::vector<std::vector<Leaf>> nodes;

    // leaf_of_rank is the leaf of the element at each rank
    explicit MaxTree2D(const std::vector<Leaf> &leaf_of_rank)
          : values(leaf_of_rank.size(), std::numeric_limits<Score>::lowest()) {
        const size_t size = leaf_of_rank.size();
        size_t base = 1;
        while (base < size) {
            base *= 2;
        }

        for (size_t width = 1; width <= base; width *= 2) {
            if (leaves.empty()) {
                leaves.emplace_back(leaf_of_rank);
            } else {
                // each block is two blocks of half the size, merged
                const std::vector<Leaf> &halves = leaves.back();
                std::vector<Leaf> merged(size);
                for (size_t begin = 0; begin < size; begin += width) {
                    const size_t mid = std::min(begin + width / 2, size);
                    const size_t end = std::min(begin + width, size);
                    std::merge(halves.begin() + begin, halves.begin() + mid,
                               halves.begin() + mid, halves.begin() + end,
                               merged.begin() + begin);
                }

                leaves.emplace_back(std::move(merged));
            }

            nodes.emplace_back(2 * base, none);
        }
    }

    // of two leaves, the one with the higher value
    Leaf get_best(Leaf a, Leaf b) const {
        if (a == none || b == none)
            return a == none ? b : a;

        return values[a] < values[b] ? b : a;
    }

    // where leaf is, or would be, among the ones from begin to before end of the
    // block of the size 1 << level that begins at the rank block
    size_t find(size_t level, size_t block, size_t begin, size_t end, size_t leaf) const {
        const auto first = leaves[level].begin() + block;
        return std::lower_bound(first + begin, first + end, static_cast<Leaf>(leaf)) - first;
    }

    void set(size_t rank, size_t leaf, Score value) {
        values[leaf] = value;
        for (size_t level = 0; level < leaves.size(); ++level) {
            const size_t width = static_cast<size_t>(1) << level;
            const size_t block = rank & ~(width - 1);
            const size_t block_size = std::min(width, values.size() - block);
            Leaf *tree = nodes[level].data() + 2 * block;
            size_t node = width + find(level, block, 0, block_size, leaf);
            tree[node] = static_cast<Leaf>(leaf);
            for (node /= 2; node; node /= 2) {
                tree[node] = get_best(tree[2 * node], tree[2 * node + 1]);
            }
        }
    }

    // the leaf with the highest value among the ones from begin to before end of
    // the block of the size 1 << level that begins at the rank block, none if none of
    // them was set
    Leaf get(size_t level, size_t block, size_t begin, size_t end) const {
        const size_t width = static_cast<size_t>(1) << level;
        const Leaf *tree = nodes[level].data() + 2 * block;
        Leaf best = none;
        for (begin += width, end += width; begin < end; begin /= 2, end /= 2) {
            if (begin & 1)
                best = get_best(best, tree[begin++]);

            if (end & 1)
                best = get_best(best, tree[--end]);
        }

        return best;
    }

    // Calls callback with the leaf and the value of each of the leaves before the leaf
    // num_leaves that are before the rank num_ranks and that were set, the one with the
    // highest value first, until it returns false. ranges is what it works with
    template <typename Callback>
    void for_each_best(size_t num_ranks, size_t num_leaves, std::vector<TreeRange<Score>> &ranges,
                       const Callback &callback) const {
        auto push = [&](size_t level, size_t block, size_t range_begin, size_t range_end) {
            if (range_begin >= range_end)
                return;

            const Leaf leaf = get(level, block, range_begin, range_end);
            if (leaf == none)
                return;

            ranges.push_back({ values[leaf], leaf, range_begin, range_end, level, block });
            std::push_heap(ranges.begin(), ranges.end());
        };

        ranges.clear();
        for (size_t level = 0; level < leaves.size(); ++level) {
            const size_t width = static_cast<size_t>(1) << level;
            if (num_ranks & width) {
                const size_t block = num_ranks & ~(2 * width - 1);
                push(level, block, 0, find(level, block, 0, width, num_leaves));
            }
        }

        while (!ranges.empty()) {
            std::pop_heap(ranges.begin(), ranges.end());
            TreeRange<Score> best = ranges.back();
            ranges.pop_back();
            if (!callback(best.leaf, best.value))
                return;

            const size_t at = find(best.level, best.block, best.begin, best.end, best.leaf);
            push(best.level, best.block, best.begin, at);
            push(best.level, best.block, at + 1, best.end);
        }
    }
};
