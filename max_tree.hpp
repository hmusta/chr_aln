#pragma once

#include <algorithm>
#include <limits>
#include <utility>
#include <vector>

#include <cstddef>
#include <cstdint>

// What MaxTree and MaxTree2D have in common: a lookup of the leaves with the highest
// values, the highest one first. The leaves that are left to look at are split into
// ranges, each with the one of its leaves that has the highest value, and these are kept
// in a heap. The best range is taken from it and what is left of that range goes back in
// as two smaller ones. The caller has the heap, so that it can be used again, and so
// that there can be several lookups in a tree at once, each with a heap of its own.
template <typename Score>
class MaxTreeBase {
  public:
    // leaves that are looked up together and the one of them with the highest value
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

  protected:
    // only as a part of one of the trees
    MaxTreeBase() = default;
    ~MaxTreeBase() = default;

    static void push_range(std::vector<TreeRange> &ranges, const TreeRange &range) {
        ranges.push_back(range);
        std::push_heap(ranges.begin(), ranges.end());
    }

    // Takes the ranges out of the heap, the one with the highest value first. For each,
    // it calls callback with its leaf and its value, and if that returns true, it calls
    // split with the range, which pushes what is left of it. It goes on until the heap
    // is empty or callback returns false
    template <typename Callback, typename Split>
    static void pop_ranges(std::vector<TreeRange> &ranges, const Callback &callback, const Split &split) {
        while (!ranges.empty()) {
            std::pop_heap(ranges.begin(), ranges.end());
            TreeRange best = ranges.back();
            ranges.pop_back();
            if (!callback(best.leaf, best.value))
                return;

            split(best);
        }
    }
};

// Leaves that each get a value, and the highest value among the ones from one leaf to
// before another
template <typename Score>
class MaxTree : public MaxTreeBase<Score> {
  public:
    using typename MaxTreeBase<Score>::TreeRange;

    static constexpr size_t none = std::numeric_limits<size_t>::max();

    explicit MaxTree(size_t num_leaves) {
        while (base_ < num_leaves) {
            base_ *= 2;
        }

        nodes_.assign(2 * base_, { std::numeric_limits<Score>::lowest(), none });
    }

    void set(size_t leaf, Score value) { assign(leaf, { value, leaf }); }

    // the leaf is as it was before it was set
    void unset(size_t leaf) { assign(leaf, { std::numeric_limits<Score>::lowest(), none }); }

    // the highest value from the leaf begin to before the leaf end, and its leaf,
    // which is none if none of them was set
    std::pair<Score, size_t> get(size_t begin, size_t end) const {
        std::pair<Score, size_t> best(std::numeric_limits<Score>::lowest(), none);
        for (begin += base_, end += base_; begin < end; begin /= 2, end /= 2) {
            if (begin & 1)
                best = std::max(best, nodes_[begin++]);

            if (end & 1)
                best = std::max(best, nodes_[--end]);
        }

        return best;
    }

    // Calls callback with the leaf and the value of each of the leaves from begin to
    // before end that were set, the one with the highest value first, until it returns
    // false. ranges is the heap that it works with
    template <typename Callback>
    void for_each_best(size_t begin, size_t end, std::vector<TreeRange> &ranges,
                       const Callback &callback) const {
        auto push = [&](size_t range_begin, size_t range_end) {
            if (range_begin >= range_end)
                return;

            auto [value, leaf] = get(range_begin, range_end);
            if (leaf != none)
                this->push_range(ranges, { value, leaf, range_begin, range_end });
        };

        ranges.clear();
        push(begin, end);
        this->pop_ranges(ranges, callback, [&](const TreeRange &best) {
            push(best.begin, best.leaf);
            push(best.leaf + 1, best.end);
        });
    }

  private:
    void assign(size_t leaf, const std::pair<Score, size_t> &value) {
        size_t node = base_ + leaf;
        nodes_[node] = value;
        for (node /= 2; node; node /= 2) {
            nodes_[node] = std::max(nodes_[2 * node], nodes_[2 * node + 1]);
        }
    }

    // the highest value among the leaves below each node and the leaf that has it
    std::vector<std::pair<Score, size_t>> nodes_;
    size_t base_ = 1;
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
class MaxTree2D : public MaxTreeBase<Score> {
  public:
    using typename MaxTreeBase<Score>::TreeRange;

    static constexpr Leaf none = std::numeric_limits<Leaf>::max();

    // leaf_of_rank is the leaf of the element at each rank
    explicit MaxTree2D(const std::vector<Leaf> &leaf_of_rank)
          : values_(leaf_of_rank.size(), std::numeric_limits<Score>::lowest()) {
        const size_t size = leaf_of_rank.size();
        size_t base = 1;
        while (base < size) {
            base *= 2;
        }

        for (size_t width = 1; width <= base; width *= 2) {
            if (leaves_.empty()) {
                leaves_.emplace_back(leaf_of_rank);
            } else {
                // each block is two blocks of half the size, merged
                const std::vector<Leaf> &halves = leaves_.back();
                std::vector<Leaf> merged(size);
                for (size_t begin = 0; begin < size; begin += width) {
                    const size_t mid = std::min(begin + width / 2, size);
                    const size_t end = std::min(begin + width, size);
                    std::merge(halves.begin() + begin, halves.begin() + mid,
                               halves.begin() + mid, halves.begin() + end,
                               merged.begin() + begin);
                }

                leaves_.emplace_back(std::move(merged));
            }

            nodes_.emplace_back(2 * base, none);
        }
    }

    // gives a value to the leaf, which is the one at the rank
    void set(size_t rank, size_t leaf, Score value) {
        values_[leaf] = value;
        assign(rank, leaf, static_cast<Leaf>(leaf));
    }

    // the leaf, which is the one at the rank, is as it was before it was set
    void unset(size_t rank, size_t leaf) {
        values_[leaf] = std::numeric_limits<Score>::lowest();
        assign(rank, leaf, none);
    }

    // Calls callback with the leaf and the value of each of the leaves before the leaf
    // num_leaves that are before the rank num_ranks and that were set, the one with the
    // highest value first, until it returns false. ranges is the heap that it works with
    template <typename Callback>
    void for_each_best(size_t num_ranks, size_t num_leaves, std::vector<TreeRange> &ranges,
                       const Callback &callback) const {
        auto push = [&](size_t level, size_t block, size_t range_begin, size_t range_end) {
            if (range_begin >= range_end)
                return;

            const Leaf leaf = get(level, block, range_begin, range_end);
            if (leaf != none)
                this->push_range(ranges, { values_[leaf], leaf, range_begin, range_end, level, block });
        };

        ranges.clear();
        for (size_t level = 0; level < leaves_.size(); ++level) {
            const size_t width = static_cast<size_t>(1) << level;
            if (num_ranks & width) {
                const size_t block = num_ranks & ~(2 * width - 1);
                push(level, block, 0, find(level, block, 0, width, num_leaves));
            }
        }

        this->pop_ranges(ranges, callback, [&](const TreeRange &best) {
            const size_t at = find(best.level, best.block, best.begin, best.end, best.leaf);
            push(best.level, best.block, best.begin, at);
            push(best.level, best.block, at + 1, best.end);
        });
    }

    // The same, for leaves of which the rank counts too: what a leaf is looked up by is
    // its value plus get_bonus(rank) for its rank, which must not get higher with the
    // rank. callback gets that sum. A block of ranks is looked up by the highest value
    // in it plus the bonus of its first rank, which none of its leaves is above, and
    // it is split in two until it is a single rank.
    template <typename Bonus, typename Callback>
    void for_each_best(size_t num_ranks, size_t num_leaves, std::vector<TreeRange> &ranges,
                       const Bonus &get_bonus, const Callback &callback) const {
        auto push = [&](size_t level, size_t block) {
            if (block >= values_.size())
                return;

            const size_t width = static_cast<size_t>(1) << level;
            const size_t end = find(level, block, 0, std::min(width, values_.size() - block), num_leaves);
            const Leaf leaf = get(level, block, 0, end);
            if (leaf != none)
                this->push_range(ranges, { values_[leaf] + get_bonus(block), leaf, 0, end, level, block });
        };

        ranges.clear();
        for (size_t level = 0; level < leaves_.size(); ++level) {
            const size_t width = static_cast<size_t>(1) << level;
            if (num_ranks & width)
                push(level, num_ranks & ~(2 * width - 1));
        }

        while (!ranges.empty()) {
            std::pop_heap(ranges.begin(), ranges.end());
            const TreeRange best = ranges.back();
            ranges.pop_back();
            if (!best.level) {
                if (!callback(best.leaf, best.value))
                    return;

                continue;
            }

            push(best.level - 1, best.block);
            push(best.level - 1, best.block + (static_cast<size_t>(1) << (best.level - 1)));
        }
    }

  private:
    // puts entry, which is the leaf or none, where the leaf at the rank is in each
    // block that has it
    void assign(size_t rank, size_t leaf, Leaf entry) {
        for (size_t level = 0; level < leaves_.size(); ++level) {
            const size_t width = static_cast<size_t>(1) << level;
            const size_t block = rank & ~(width - 1);
            const size_t block_size = std::min(width, values_.size() - block);
            Leaf *tree = nodes_[level].data() + 2 * block;
            size_t node = width + find(level, block, 0, block_size, leaf);
            tree[node] = entry;
            for (node /= 2; node; node /= 2) {
                tree[node] = get_best(tree[2 * node], tree[2 * node + 1]);
            }
        }
    }

    // of two leaves, the one with the higher value
    Leaf get_best(Leaf a, Leaf b) const {
        if (a == none || b == none)
            return a == none ? b : a;

        return values_[a] < values_[b] ? b : a;
    }

    // where leaf is, or would be, among the ones from begin to before end of the
    // block of the size 1 << level that begins at the rank block
    size_t find(size_t level, size_t block, size_t begin, size_t end, size_t leaf) const {
        const auto first = leaves_[level].begin() + block;
        return std::lower_bound(first + begin, first + end, static_cast<Leaf>(leaf)) - first;
    }

    // the leaf with the highest value among the ones from begin to before end of
    // the block of the size 1 << level that begins at the rank block, none if none of
    // them was set
    Leaf get(size_t level, size_t block, size_t begin, size_t end) const {
        const size_t width = static_cast<size_t>(1) << level;
        const Leaf *tree = nodes_[level].data() + 2 * block;
        Leaf best = none;
        for (begin += width, end += width; begin < end; begin /= 2, end /= 2) {
            if (begin & 1)
                best = get_best(best, tree[begin++]);

            if (end & 1)
                best = get_best(best, tree[--end]);
        }

        return best;
    }

    // the value of each leaf
    std::vector<Score> values_;

    // for each block size, the leaves of each block in their order, and for each
    // node of each block's tree the leaf with the highest value below it. The
    // nodes of the block that begins at the rank r are the ones from 2 * r
    std::vector<std::vector<Leaf>> leaves_;
    std::vector<std::vector<Leaf>> nodes_;
};
