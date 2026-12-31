#pragma once

enum QueryType {
    GET,
    SET,
    ADD
};

struct Query {
    int l;
    long long v;
    QueryType type = GET;

    Query() = default;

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

