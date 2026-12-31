#pragma once

#include <vector>

struct SegmentTreeSeq {
protected:
    explicit SegmentTreeSeq(int n);

    struct Node {
        long long sum = 0;
        long long add = 0;
    };

    std::vector<Node> tree;
    int size;

    virtual void build(std::vector<int>&a, int x, int lx, int rx);

    void push(int x, int lx, int rx);

public:
    virtual void add(int l, int r, long long v, int x, int lx, int rx);

    virtual void set(int i, int v, int x, int lx, int rx);

    virtual long long get(int l, int r, int x, int lx, int rx);

    SegmentTreeSeq(std::vector<int>&a);
    virtual ~SegmentTreeSeq() = default;

    void add(int l, int r, int v);

    void set(int i, int v);

    long long get(int l, int r);
};

int get_size(int n);
