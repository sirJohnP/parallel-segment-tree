#include "seg_tree_par.h"
#include "seg_tree_seq.h"
#include "seg_tree_seq_batch.h"

#include <random>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <vector>

std::mt19937 gen{67};

const int ARRAY_SIZE = 1e7;
const int BATCH_SIZE = 5e5;

int main(int argc, char* argv[]) {
    std::vector<int> a(ARRAY_SIZE);
    for (int& value : a) {
        value = gen();
    }

    std::vector<std::vector<Batch>> batches(3);
    for (std::size_t i = 0; i < 3; i++) {
        batches[i].resize(BATCH_SIZE);
        for (std::size_t j = 0; j < BATCH_SIZE; j++) {
            int x = gen() % ARRAY_SIZE;
            int y = gen() % ARRAY_SIZE;
            int l = std::min(x, y);
            int r = std::max(x, y) + 1;

            int v = gen();
            batches[i][j] = Batch(l, r, v, static_cast<QueryType>(i));
        }
    }

    auto start = std::chrono::steady_clock::now();
    if (argv[1][0] == 'p') {
        SegmentTreePar sg(a, BATCH_SIZE);

        start = std::chrono::steady_clock::now();

        for (int i = 0; i < 3; i++) {
            switch (static_cast<QueryType>(i)) {
                case GET:
                    sg.get(batches[i]);
                    break;
                case ADD:
                    sg.add(batches[i]);
                    break;
                case SET:
                    sg.set(batches[i]);
                    break;

            };
        }
    } else if (argv[1][0] == 'b') {
        SegmentTreeSeqBatch sg(a);

        start = std::chrono::steady_clock::now();

        for (int i = 0; i < 3; i++) {
            switch (static_cast<QueryType>(i)) {
                case GET:
                    sg.get(batches[i]);
                    break;
                case ADD:
                    sg.add(batches[i]);
                    break;
                case SET:
                    sg.set(batches[i]);
                    break;

            };
        }
    } else {
        SegmentTreeSeq sg(a);

        start = std::chrono::steady_clock::now();

        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < BATCH_SIZE; j++) {
                switch (batches[i][j].type) {
                    case GET:
                        sg.get(batches[i][j].l, batches[i][j].r);
                        break;
                    case ADD:
                        sg.add(batches[i][j].l, batches[i][j].r, batches[i][j].v);
                        break;
                    default:
                        sg.set(batches[i][j].l, batches[i][j].v);
                        break;
                }
            }
        }
    }
    std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;

    std::printf("%.2f\n", elapsed.count());
    return 0;
}
