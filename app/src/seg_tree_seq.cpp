#include "seg_tree_seq.h"

int get_size(int n) {
    int size = 1;
    while (size < n) {
        size *= 2;
    }
    return size;
}

SegmentTreeSeq::SegmentTreeSeq(int n) {
    size = get_size(n);
    tree.resize(2 * size - 1);
}

SegmentTreeSeq::SegmentTreeSeq(std::vector<int>& a) : SegmentTreeSeq(a.size()) {
    build(a, 0, 0, size);
}

void SegmentTreeSeq::add(int l, int r, int v) {
    add(l, r, v, 0, 0, size);
}

void SegmentTreeSeq::set(int i, int v) {
    set(i, v, 0, 0, size);
}

long long SegmentTreeSeq::get(int l, int r) {
    return get(l, r, 0, 0, size);
}

void SegmentTreeSeq::build(std::vector<int>&a, int x, int lx, int rx) {
    if (rx - lx == 1) {
        if (lx < a.size()) {
            tree[x].sum = a[lx];
        }
    } else {
        int m = (rx + lx) / 2;
        build(a, 2 * x + 1, lx, m);
        build(a, 2 * x + 2, m, rx);
        tree[x].sum = tree[2 * x + 1].sum + tree[2 * x + 2].sum;
    }

}

void SegmentTreeSeq::push(int x, int lx, int rx) {
    if (rx - lx > 1) {
        tree[2 * x + 1].sum += tree[x].add * (rx - lx) / 2;
        tree[2 * x + 1].add += tree[x].add;
        tree[2 * x + 2].sum += tree[x].add * (rx - lx) / 2;
        tree[2 * x + 2].add += tree[x].add;
    }
    tree[x].add = 0;
}

void SegmentTreeSeq::add(int l, int r, long long v, int x, int lx, int rx) {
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
    add(l, r, v, 2 * x + 1, lx, m);
    add(l, r, v, 2 * x + 2, m, rx);
    tree[x].sum = tree[2 * x + 1].sum + tree[2 * x + 2].sum; 
}

void SegmentTreeSeq::set(int i, int v, int x, int lx, int rx) {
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

long long SegmentTreeSeq::get(int l, int r, int x, int lx, int rx) {
    if (rx <= l || r <= lx) {
        return 0LL;
    }
    if (l <= lx && rx <= r) {
        return tree[x].sum;
    }
    push(x, lx, rx);
    int m = (rx + lx) / 2;
    return get(l, r, 2 * x + 1, lx, m) + get(l, r, 2 * x + 2, m, rx);
}