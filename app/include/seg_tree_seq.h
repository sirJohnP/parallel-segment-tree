#pragma once

#include <vector>

class SegmentTreeSeq {
    struct Node {
        long long sum = 0;
        long long add = 0;
    };

    std::vector<Node> tree;
    int size;

    void build(std::vector<int>&a, int x, int lx, int rx);

    void push(int x, int lx, int rx);

    void add(int l, int r, int v, int x, int lx, int rx);

    void set(int i, int v, int x, int lx, int rx);

    long long get(int l, int r, int x, int lx, int rx);

public:
    SegmentTreeSeq(std::vector<int>&a);

    void add(int l, int r, int v);

    void set(int i, int v);

    long long get(int l, int r);


};

int get_size(int n);
