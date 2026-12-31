#include "seg_tree_seq_batch.h"
#include "seg_tree_seq.h"

#include <algorithm>

SegmentTreeSeqBatch::SegmentTreeSeqBatch(int n) : SegmentTreeSeq(n), get_ans(n + 1) {}

SegmentTreeSeqBatch::SegmentTreeSeqBatch(std::vector<int>& a) : SegmentTreeSeqBatch(a.size()) {
    build(a, 0, 0, size);
}

void SegmentTreeSeqBatch::get(std::vector<Batch>&batch) {
    std::vector<Query> tmp_queries(batch.size() * 2);
    for (std::size_t i = 0; i < batch.size(); i++) {
        tmp_queries[2 * i].l = batch[i].l;
        tmp_queries[2 * i].v = 0;

        tmp_queries[2 * i + 1].l = batch[i].r;
        tmp_queries[2 * i + 1].v = 0;
    }

    std::sort(tmp_queries.begin(), tmp_queries.end());
    auto last_unique = std::unique(tmp_queries.begin(), tmp_queries.end());

    queries = std::vector<Query>(tmp_queries.begin(), last_unique);

    int sz = queries.size();

    getq(0, sz, 0, 0, size);

    for (std::size_t i = 0; i < sz; i++) {
        get_ans[queries[i].l] = queries[i].v;
    }

    for (std::size_t i = 0; i < batch.size(); i++) {
        batch[i].v = get_ans[batch[i].l] - get_ans[batch[i].r];
    }
}

void SegmentTreeSeqBatch::add(std::vector<Batch>&batch) {
    std::vector<Query> tmp_queries(batch.size() * 2);
    for (std::size_t i = 0; i < batch.size(); i++) {
        tmp_queries[2 * i].l = batch[i].l;
        tmp_queries[2 * i].v = batch[i].v;

        tmp_queries[2 * i + 1].l = batch[i].r;
        tmp_queries[2 * i + 1].v = -batch[i].v;
    }

    std::sort(tmp_queries.begin(), tmp_queries.end());

    queries = tmp_queries;

    addq(0, queries.size(), 0, 0, size);
}

void SegmentTreeSeqBatch::set(std::vector<Batch>&batch) {
    std::vector<Query> tmp_queries(batch.size());
    for (std::size_t i = 0; i < batch.size(); i++) {
        tmp_queries[i].l = batch[i].l;
        tmp_queries[i].v = batch[i].v;
    }

    std::stable_sort(tmp_queries.begin(), tmp_queries.end());
    std::reverse(tmp_queries.begin(), tmp_queries.end());

    auto last_unique = std::unique(tmp_queries.begin(), tmp_queries.end());

    queries = std::vector<Query>(tmp_queries.begin(), last_unique);
    std::reverse(queries.begin(), queries.end());

    setq(0, queries.size(), 0, 0, size);
}

int SegmentTreeSeqBatch::partition(int lq, int rq, int x, int m) {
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

void SegmentTreeSeqBatch::getq(int lq, int rq, int x, int lx, int rx) {
    if (rq <= lq) {
        return;
    }
    if (rq - lq == 1) {
        queries[lq].v += get(queries[lq].l, size, x, lx, rx);
        return;
    }

    if (rx - lx == 1) {
        for (std::size_t i = lq; i < rq; i++) {
            queries[i].v += tree[x].sum;
        }
        return;
    }

    push(x, lx, rx);

    int m = (rx + lx) / 2;

    for (std::size_t i = lq; i < rq; i++) {
        if (queries[i].l < m) {
            queries[i].v += tree[2 * x + 2].sum;
        }
    }

    int mq = partition(lq, rq, x, m);
    if (mq == -1) {
        getq(lq, rq, 2 * x + 2, m, rx);
    } else {
        getq(lq, mq + 1, 2 * x + 1, lx, m);
        getq(mq + 1, rq, 2 * x + 2, m, rx);
    }
}

static long long accumulate(const std::vector<Query>&queries, int lq, int rq, int m) {
    if (rq - lq < 1) {
        return 0;
    }
    if (rq - lq == 1) {
        return queries[lq].l < m ? queries[lq].v : 0;
    }

    int mq = (rq + lq) / 2;

    long long left_res, right_res;
    left_res = accumulate(queries, lq, mq, m);
    right_res = accumulate(queries, mq, rq, m);

    return left_res + right_res;
}

void SegmentTreeSeqBatch::addq(int lq, int rq, int x, int lx, int rx) {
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
        addq(lq, mq + 1, 2 * x + 1, lx, m);
        addq(mq + 1, rq, 2 * x + 2, m, rx);
    }

    tree[x].sum = tree[2 * x + 1].sum + tree[2 * x + 2].sum;
}

void SegmentTreeSeqBatch::setq(int lq, int rq, int x, int lx, int rx) {
    if (rq <= lq) {
        return;
    }
    if (rq - lq == 1) {
        set(queries[lq].l, queries[lq].v, x, lx, rx);
        return;
    }

    if (rx - lx == 1) {
        for (std::size_t i = lq; i < rq; i++) {
            if (queries[i].l == lx) {
                tree[x].sum = queries[i].v;
            }
        }
        return;
    }

    push(x, lx, rx);
    int m = (rx + lx) / 2;

    int mq = partition(lq, rq, x, m);
    if (mq == -1) {
        setq(lq, rq, 2 * x + 2, m, rx);
    } else {
        setq(lq, mq + 1, 2 * x + 1, lx, m);
        setq(mq + 1, rq, 2 * x + 2, m, rx);
    }

    tree[x].sum = tree[2 * x + 1].sum + tree[2 * x + 2].sum;
}
