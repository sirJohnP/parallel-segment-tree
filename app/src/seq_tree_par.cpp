#include "seg_tree_par.h"

#include <parlay/parallel.h>
#include <parlay/primitives.h>
#include <parlay/sequence.h>

QueryType from_size_t(std::size_t x) {
    return static_cast<QueryType>(x);
}

SegmentTreePar::SegmentTreePar(std::vector<int>& a) {
    size = get_size(a.size());
    tree.resize(2 * size - 1);
    get_ans.resize(a.size() + 1);
    build(a, 0, 0, size);
}

void SegmentTreePar::add(int l, int r, int v) {
    add(l, r, v, 0, 0, size);
}

void SegmentTreePar::set(int i, int v) {
    set(i, v, 0, 0, size);
}

long long SegmentTreePar::get(int l, int r) {
    return get(l, r, 0, 0, size);
}

void SegmentTreePar::get(std::vector<Batch>&batch) {
    parlay::sequence<Query> tmp_queries(batch.size() * 2);
    parlay::parallel_for(0, batch.size(), 
        [&](long i) {
            tmp_queries[2 * i].l = batch[i].l;
            tmp_queries[2 * i].v = 0;
            
            tmp_queries[2 * i + 1].l = batch[i].r;
            tmp_queries[2 * i + 1].v = 0;
        },
        MIN_SEGMENT_SIZE
    );

    parlay::stable_sort_inplace(tmp_queries);

    queries = parlay::unique(tmp_queries);

    int sz = queries.size();
    // The suffix starting at n is empty, so get_ans[n] always stays zero.
    if (sz > 0 && queries.back().l == static_cast<int>(get_ans.size() - 1)) {
        --sz;
    }

    getq(0, sz, 0, 0, size);
    
    parlay::parallel_for(0, sz, 
        [&](long i) {
            get_ans[queries[i].l] = queries[i].v;
        }, 
        MIN_SEGMENT_SIZE
    );

    parlay::parallel_for(0, batch.size(), 
        [&](long i) {
            batch[i].v = get_ans[batch[i].l] - get_ans[batch[i].r];
        },
        MIN_SEGMENT_SIZE
    );
}


void SegmentTreePar::add(std::vector<Batch>&batch) {
    parlay::sequence<Query> tmp_queries(2 * batch.size());
    parlay::parallel_for(0, batch.size(), 
        [&](long i) {
            tmp_queries[2 * i].l = batch[i].l;
            tmp_queries[2 * i].v = batch[i].v;

            tmp_queries[2 * i + 1].l = batch[i].r;
            tmp_queries[2 * i + 1].v = -batch[i].v;
        },
        MIN_SEGMENT_SIZE
    );

    parlay::stable_sort_inplace(tmp_queries);

    queries = tmp_queries;

    addq(0, queries.size(), 0, 0, size);
}

void SegmentTreePar::set(std::vector<Batch>&batch) {
    parlay::sequence<Query> tmp_queries(batch.size());
    parlay::parallel_for(0, batch.size(), 
        [&](long i) {
            tmp_queries[i].l = batch[i].l;
            tmp_queries[i].v = batch[i].v;
        },
        MIN_SEGMENT_SIZE
    );

    parlay::stable_sort_inplace(tmp_queries);
    parlay::reverse_inplace(tmp_queries);

    queries = parlay::unique(tmp_queries);
    parlay::reverse_inplace(queries);

    setq(0, queries.size(), 0, 0, size);
    
}

void SegmentTreePar::push(int x, int lx, int rx) {
    if (rx - lx > 1) {
        tree[2 * x + 1].sum += tree[x].add * (rx - lx) / 2;
        tree[2 * x + 1].add += tree[x].add;
        tree[2 * x + 2].sum += tree[x].add * (rx - lx) / 2;
        tree[2 * x + 2].add += tree[x].add;
    }
    tree[x].add = 0;
}

int SegmentTreePar::partition(int lq, int rq, int x, int m) {
    if (rq <= lq || queries[lq].l >= m) {
        return -1;
    }

    while (rq - lq > 1) {
        int mq = (rq + lq) / 2;
        if (queries[mq].l < m) {
            lq = mq;
        } else {
            rq = mq;
        }
    }
    return lq;
}

void SegmentTreePar::getq(int lq, int rq, int x, int lx, int rx) {
    if (rq <= lq) {
        return;
    }
    if (rq - lq == 1) {
        queries[lq].v += get(queries[lq].l, size, x, lx, rx);
        return;
    }

    if (rx - lx == 1) {
        parlay::parallel_for(lq, rq, 
            [&](long i) {queries[i].v += tree[x].sum;},
            MIN_SEGMENT_SIZE
        );
        return;
    }

    push(x, lx, rx);

    int m = (rx + lx) / 2;

    parlay::parallel_for(lq, rq, 
        [&](long i) {
            if (queries[i].l < m) {
                queries[i].v += tree[2 * x + 2].sum;
            }
        }
    );

    int mq = partition(lq, rq, x, m);
    if (mq == -1) {
        getq(lq, rq, 2 * x + 2, m, rx);
    } else {
        parlay::par_do(
            [&]() {getq(lq, mq + 1, 2 * x + 1, lx, m);},
            [&]() {getq(mq + 1, rq, 2 * x + 2, m, rx);}
        );
    }
}

long long accumulate(parlay::sequence<Query>&queries, int lq, int rq, int m) {
    if (rq - lq < 1) {
        return 0;
    }
    if (rq - lq == 1) {
        return queries[lq].l < m ? queries[lq].v : 0;
    }

    int mq = (rq + lq) / 2;

    long long left_res, right_res;
    parlay::par_do(
        [&]() {left_res = accumulate(queries, lq, mq, m);},
        [&](){right_res = accumulate(queries, mq, rq, m);}
    );

    return left_res + right_res;
}

void SegmentTreePar::addq(int lq, int rq, int x, int lx, int rx) {
    if (rq <= lq) {
        return;
    }
    if (rq - lq == 1) {
        add(queries[lq].l, size, queries[lq].v, x, lx, rx);
        return;
    }

    if (rx - lx == 1) {
        tree[x].sum += accumulate(queries, lq, rq, size);
        return;
    }

    push(x, lx, rx);

    int m = (rx + lx) / 2;

    long long add_right = accumulate(queries, lq, rq, m);

    tree[2 * x + 2].add += add_right;
    tree[2 * x + 2].sum += (rx - m) * add_right;

    int mq = partition(lq, rq, x, m);
    if (mq == -1) {
        addq(lq, rq, 2 * x + 2, m, rx);
    } else {
        parlay::par_do(
            [&]() {addq(lq, mq + 1, 2 * x + 1, lx, m);},
            [&]() {addq(mq + 1, rq, 2 * x + 2, m, rx);}
        );
    }

    tree[x].sum = tree[2 * x + 1].sum + tree[2 * x + 2].sum;
}

void SegmentTreePar::setq(int lq, int rq, int x, int lx, int rx) {
    if (rq <= lq) {
        return;
    }
    if (rq - lq == 1) {
        set(queries[lq].l, queries[lq].v, x, lx, rx);
        return;
    }

    if (rx - lx == 1) {
        parlay::parallel_for(lq, rq, 
            [&](long i) {
                if (queries[i].l == lx) {
                    tree[x].sum = queries[i].v;
                }
            },
            MIN_SEGMENT_SIZE
        );
        return;
    }

    push(x, lx, rx);
    int m = (rx + lx) / 2;

    int mq = partition(lq, rq, x, m);
    if (mq == -1) {
        setq(lq, rq, 2 * x + 2, m, rx);
    } else {
        parlay::par_do(
            [&]() {setq(lq, mq + 1, 2 * x + 1, lx, m);},
            [&]() {setq(mq + 1, rq, 2 * x + 2, m, rx);}
        );
    }

    tree[x].sum = tree[2 * x + 1].sum + tree[2 * x + 2].sum;
}

void SegmentTreePar::build(std::vector<int>&a, int x, int lx, int rx) {
    if (rx - lx == 1) {
        if (lx < a.size()) {
            tree[x].sum = a[lx];
        }
    } else {
        int m = (rx + lx) / 2;
        if (rx - lx <= MIN_SEGMENT_SIZE) {
            build(a, 2 * x + 1, lx, m);
            build(a, 2 * x + 2, m, rx);
        } else {
            parlay::par_do(
                [&]{build(a, 2 * x + 1, lx, m);},
                [&]{build(a, 2 * x + 2, m, rx);}
            );
        }
        tree[x].sum = tree[2 * x + 1].sum + tree[2 * x + 2].sum;
    }
}

void SegmentTreePar::add(int l, int r, long long v, int x, int lx, int rx) {
    if (rx <= l || r <= lx) {
        return;
    }
    if (l <= lx && rx <= r) {
        tree[x].sum += 1LL * v * (rx - lx);
        tree[x].add += v;
        return;
    }
    push(x, lx, rx);
    int m = (rx + lx) / 2;
    if (rx - lx > MIN_SEGMENT_SIZE) {
        parlay::par_do(
            [&]{add(l, r, v, 2 * x + 1, lx, m);},
            [&]{add(l, r, v, 2 * x + 2, m, rx);}
        );
    } else {
        add(l, r, v, 2 * x + 1, lx, m);
        add(l, r, v, 2 * x + 2, m, rx);
    }
    tree[x].sum = tree[2 * x + 1].sum + tree[2 * x + 2].sum; 
}

void SegmentTreePar::set(int i, int v, int x, int lx, int rx) {
    if (rx - lx == 1) {
        tree[x].sum = v;
        return;
    }
    push(x, lx, rx);
    int m = (rx + lx) / 2;
    if (i < m) {
        set(i, v, 2 * x + 1, lx, m);
    } else {
        set(i, v, 2 * x + 2, m, rx);
    }
    tree[x].sum = tree[2 * x + 1].sum + tree[2 * x + 2].sum; 
}

long long SegmentTreePar::get(int l, int r, int x, int lx, int rx) {
    if (rx <= l || r <= lx) {
        return 0LL;
    }
    if (l <= lx && rx <= r) {
        return tree[x].sum;
    }
    push(x, lx, rx);
    int m = (rx + lx) / 2;
    long long left_res, right_res;
    if (rx - lx <= MIN_SEGMENT_SIZE) {
            parlay::par_do(
            [&]{left_res = get(l, r, 2 * x + 1, lx, m);},
            [&]{right_res = get(l, r, 2 * x + 2, m, rx);}
        );
    } else {
        left_res = get(l, r, 2 * x + 1, lx, m);
        right_res = get(l, r, 2 * x + 2, m, rx);
    }
    return left_res + right_res;
}
