#pragma once

#include "rows.hpp"

namespace paracosm::safe_update {

// A triangle is a direct edge joined with a length-two path. A square
// joins two length-two paths. This immutable dictionary holds possible
// endpoint PAIRS only. Membership can reject a pair, never create a match.
// The two path masses live in the private state of a binding and slice.
struct CyclePairs {
    static constexpr uint absent = UINT32_MAX;
    static constexpr size_t maxPairs = 1u << 21;
    std::vector<uint64_t> keys;
    std::vector<uint> slots;
    std::array<std::vector<uint>, 2> first, next, heavy;
    uint cached[2]{};

    static uint64_t key(uint x, uint y) { return (uint64_t{x} << 32) | y; }
    uint vertex(uint id, uint end) const {
        return end ? uint(keys[id]) : uint(keys[id] >> 32);
    }

    size_t bucket(uint64_t k) const {
        uint64_t h = k * 0x9e3779b97f4a7c15ULL;
        size_t mask = slots.size() - 1;
        size_t b = (h ^ (h >> 32)) & mask;
        while (slots[b] != absent && keys[slots[b]] != k)
            b = (b + 1) & mask;
        return b;
    }

    void rebuild(size_t size) {
        slots.assign(size, absent);
        for (uint j = 0; j < keys.size(); ++j)
            slots[bucket(keys[j])] = j;
    }

    bool insert(uint x, uint y, size_t capacity = maxPairs, uint *offset = nullptr) {
        if (keys.size() * 2 >= slots.size())
            rebuild(std::max<size_t>(256, 2 * slots.size()));
        uint64_t k = key(x, y);
        auto &id = slots[bucket(k)];
        if (id == absent) {
            if (keys.size() >= capacity)
                return false;
            id = keys.size();
            keys.push_back(k);
        }
        if (offset)
            *offset = id;
        return true;
    }

    uint lookup(uint x, uint y) const {
        return slots.empty() ? absent : slots[bucket(key(x, y))];
    }

    void intersect(const std::vector<uint8_t> &both) {
        size_t used = 0;
        for (size_t j = 0; j < keys.size(); ++j)
            if (both[j])
                keys[used++] = keys[j];
        keys.resize(used);
        keys.shrink_to_fit();
        rebuild(std::bit_ceil(2 * used + 1));
    }

    // A high-degree endpoint caches the sum over all opposite
    // endpoints. Changing its weight then visits only those neighbors
    // whose own cache must be maintained. Low-degree endpoints keep
    // ordinary incidence lists.
    void classify(uint end, size_t n, const uint *id, uint threshold) {
        auto &index = heavy[end];
        index.resize(n);
        for (uint j = 0; j < keys.size(); ++j)
            ++index[id[vertex(j, end)]];
        for (uint &degree : index)
            degree = degree >= threshold ? cached[end]++ : absent;
        if (!cached[end])
            index.clear();
    }
    uint cache(uint end, uint k) const {
        return cached[end] ? heavy[end][k] : absent;
    }
    void link(uint end, size_t n, const uint *id, const uint *other) {
        first[end].assign(n, absent);
        next[end].resize(keys.size());
        for (uint j = 0; j < keys.size(); ++j) {
            uint k = id[vertex(j, end)];
            if (cache(end, k) != absent &&
                (!cached[end ^ 1] || cache(end ^ 1, other[vertex(j, end ^ 1)]) == absent))
                continue;
            auto &head = first[end][k];
            next[end][j] = head;
            head = j;
        }
    }
};

} // namespace paracosm::safe_update
