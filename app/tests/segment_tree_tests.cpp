#include "seg_tree_par.h"
#include "seg_tree_seq.h"
#include "seg_tree_seq_batch.h"

#include <algorithm>
#include <climits>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <string_view>
#include <vector>

namespace {

using Values = std::vector<long long>;

void check(const Values& values, int l, int r, long long actual, int step) {
    const auto expected = std::accumulate(values.begin() + l, values.begin() + r, 0LL);
    if (actual != expected) {
        std::cerr << "n=" << values.size() << ", step=" << step
                  << ", get(" << l << ", " << r << ") expected " << expected
                  << ", got " << actual << '\n';
        std::exit(EXIT_FAILURE);
    }
}

template<class Tree>
void check_all(Tree& tree, const Values& values, int step) {
    const int n = values.size();
    for (int l = 0; l <= n; ++l) {
        for (int r = l; r <= n; ++r) {
            check(values, l, r, tree.get(l, r), step);
        }
    }
}

template<class Tree>
void test_single_queries() {
    std::vector<std::vector<int>> cases{
        {}, {42}, {INT_MAX, INT_MAX, -1, 0}, {3, -7, 0, 9, INT_MIN}
    };
    for (auto& input : cases) {
        const int n = input.size();
        Tree tree(input);
        Values values(input.begin(), input.end());
        check_all(tree, values, 0);
        tree.add(0, n, INT_MAX);
        tree.add(n, n, 5);
        for (auto& v : values) {
            v += INT_MAX;
        }
        if (n > 0) {
            tree.set(n - 1, INT_MIN);
            values.back() = INT_MIN;
        }
        check_all(tree, values, 1);
    }

    std::mt19937 rng(42);
    std::uniform_int_distribution<int> value(-1000000, 1000000);
    for (int n : {17, 512, 1024, 1025}) {
        std::vector<int> input(n);
        std::generate(input.begin(), input.end(), [&] { return value(rng); });
        Tree tree(input);
        Values values(input.begin(), input.end());
        std::uniform_int_distribution<int> index(0, n - 1);
        for (int step = 1; step <= 1000; ++step) {
            int l = index(rng), r = index(rng);
            if (l > r) {
                std::swap(l, r);
            }
            ++r;
            const int v = value(rng);
            switch (rng() % 3) {
                case 0:
                    tree.add(l, r, v);
                    for (int i = l; i < r; ++i) {
                        values[i] += v;
                    }
                    break;
                case 1:
                    tree.set(l, v);
                    values[l] = v;
                    break;
                case 2:
                    check(values, l, r, tree.get(l, r), step);
                    break;
            }
            check(values, 0, n, tree.get(0, n), step);
        }
    }
}

template<class Tree>
void test_batches() {
    for (int n : {1, 5, 8, 2049}) {
        std::vector<int> input(n, 3);
        Tree instance(input);
        SegmentTreeSeqBatch& tree = instance;
        Values values(input.begin(), input.end());
        std::vector<Batch> empty;
        tree.get(empty);
        tree.add(empty);
        tree.set(empty);

        std::vector<Batch> reads{{0, n - 1, 0, GET}, {0, 0, 0, GET}, {0, n - 1, 0, GET}};
        for (int i = 0; i + 1 < n; ++i) {
            reads.emplace_back(i, i + 1, 0, GET);
        }
        auto check_reads = [&](int step) {
            auto results = reads;
            tree.get(results);
            for (std::size_t i = 0; i < reads.size(); ++i) {
                check(values, reads[i].l, reads[i].r, results.at(i).v, step);
            }
            check(values, 0, n, tree.get(0, n), step);
        };
        check_reads(0);

        std::vector<Batch> adds{{n / 2, n, -7, ADD}, {0, n, INT_MAX, ADD},
                                {0, n / 2, 4, ADD}, {0, 0, 9, ADD}};
        for (int i = n - 1; i >= 0; --i) {
            adds.emplace_back(i, n, i % 11 - 5, ADD);
        }
        tree.add(adds);
        for (const auto& q : adds) {
            for (int i = q.l; i < q.r; ++i) {
                values[i] += q.v;
            }
        }
        check_reads(1);

        tree.add(0, n, -10);
        for (auto& v : values) {
            v -= 10;
        }
        std::vector<Batch> sets{{n - 1, n, 1, SET}, {0, 1, 2, SET}, {n - 1, n, -3, SET}};
        for (int i = n - 2; i > 0; i -= 2) {
            sets.emplace_back(i, i + 1, -i, SET);
        }
        tree.set(sets);
        for (const auto& q : sets) {
            values[q.l] = q.v;
        }
        check_reads(2);

        reads = {{0, n / 2, 0, GET}, {n / 3, n - 1, 0, GET}};
        check_reads(3);

        sets.clear();
        for (int i = 1; i <= 17; ++i) {
            sets.emplace_back(0, 1, i, SET);
        }
        tree.set(sets);
        values[0] = 17;
        adds = {{0, 1, INT_MIN, ADD}};
        tree.add(adds);
        values[0] += INT_MIN;
        SegmentTreeSeq& base = tree;
        check(values, 0, 1, base.get(0, 1), 4);
        check(values, 0, n, base.get(0, n), 4);
    }
}

}  // namespace

int main(int argc, char* argv[]) {
    const std::string_view mode = argc == 2 ? argv[1] : "";
    if (mode == "seq") {
        test_single_queries<SegmentTreeSeq>();
    } else if (mode == "par") {
        test_single_queries<SegmentTreePar>();
    } else if (mode == "batch") {
        test_batches<SegmentTreePar>();
    } else if (mode == "bseq") {
        test_single_queries<SegmentTreeSeqBatch>();
        test_batches<SegmentTreeSeqBatch>();
    } else {
        std::cerr << "Usage: " << argv[0] << " <seq|par|batch|bseq>\n";
        return EXIT_FAILURE;
    }
}
