#pragma once

#include "batch.h"
#include "seg_tree_seq.h"

#include <vector>

struct SegmentTreeSeqBatch : public SegmentTreeSeq {
protected:
    explicit SegmentTreeSeqBatch(int n);

    std::vector<Query> queries;
    std::vector<long long> get_ans;

    int partition(int lq, int rq, int x, int m);

    virtual void addq(int lq, int rq, int x, int lx, int rx);

    virtual void setq(int lq, int rq, int x, int lx, int rx);

    virtual void getq(int lq, int rq, int x, int lx, int rx);

public:
    SegmentTreeSeqBatch(std::vector<int>&a);

    using SegmentTreeSeq::add;
    using SegmentTreeSeq::set;
    using SegmentTreeSeq::get;

    virtual void add(std::vector<Batch>&batch);

    virtual void set(std::vector<Batch>&batch);

    virtual void get(std::vector<Batch>&batch);
};
