#pragma once

#include "batch.h"
#include "seg_tree_seq_batch.h"

inline constexpr int MIN_SEGMENT_SIZE = 1'000;

struct SegmentTreePar : public SegmentTreeSeqBatch {
protected:
    void build(std::vector<int>&a, int x, int lx, int rx) override;

    void addq(int lq, int rq, int x, int lx, int rx) override;

    void setq(int lq, int rq, int x, int lx, int rx) override;

    void getq(int lq, int rq, int x, int lx, int rx) override;

public:
    SegmentTreePar(std::vector<int>&a, std::size_t batch_size = 0);

    using SegmentTreeSeqBatch::add;
    using SegmentTreeSeqBatch::set;
    using SegmentTreeSeqBatch::get;

    void add(int l, int r, long long v, int x, int lx, int rx) override;

    void set(int i, int v, int x, int lx, int rx) override;

    long long get(int l, int r, int x, int lx, int rx) override;

    void add(std::vector<Batch>&batch) override;

    void set(std::vector<Batch>&batch) override;

    void get(std::vector<Batch>&batch) override;
};
