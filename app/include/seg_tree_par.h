#pragma once

#include <parlay/sequence.h>
#include <vector>

inline constexpr int MIN_SEGMENT_SIZE = 1'000;

enum QueryType {
    GET,
    SET,
    ADD
};

QueryType from_size_t(std::size_t x);

struct Query {
    int l;
    long long v;
    QueryType type;

    Query() {}

    Query(int l, long long v, QueryType type) : l(l), v(v), type(type) {}

    friend bool operator<(const Query&l, const Query&r) {
        return l.l < r.l;
    }

    friend bool operator==(const Query&l, const Query&r) {
        return l.l == r.l;
    }

    friend bool operator!=(const Query&l, const Query&r) {
        return !(l == r);
    }
};

struct Batch {
    int l, r;
    long long v;
    QueryType type;

    Batch() {}

    Batch(int l, int r, long long v, QueryType type) : l(l), r(r), v(v), type(type) {}

    Batch(Query&l, Query&r) : l(l.l), r(r.l), v(l.v), type(l.type) {}
};

class SegmentTreePar {
    struct Node {
        long long sum = 0;
        long long add = 0;
    };

    std::vector<Node> tree;
    parlay::sequence<Query> queries;
    std::vector<long long> get_ans;
    int size;

    int partition(int lq, int rq, int x, int m);

    void build(std::vector<int>&a, int x, int lx, int rx);

    void push(int x, int lx, int rx);

    void add(int l, int r, long long v, int x, int lx, int rx);

    void addq(int lq, int rq, int x, int lx, int rx);

    void set(int i, int v, int x, int lx, int rx);

    void setq(int lq, int rq, int x, int lx, int rx);

    long long get(int l, int r, int x, int lx, int rx);

    void getq(int lq, int rq, int x, int lx, int rx);

public:
    SegmentTreePar(std::vector<int>&a);

    void add(int l, int r, int v);

    void add(std::vector<Batch>&batch);

    void set(int i, int v);

    void set(std::vector<Batch>&batch);

    long long get(int l, int r);

    void get(std::vector<Batch>&batch);
};

int get_size(int n);
