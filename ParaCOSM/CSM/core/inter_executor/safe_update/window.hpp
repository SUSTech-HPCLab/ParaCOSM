#pragma once

#include "plan.hpp"

namespace paracosm::safe_update {

// Materialize a small conditional join only within one frozen prefix.
// Rows contain bit positions in another role's domain. Under a fixed
// prefix two choices with equal residual rows have identical suffixes.
struct JoinWindow {
    static constexpr uint width = 8, limit = 64;
    using Mask = uint64_t;
    struct Domain {
        uint values[limit], n;
        uint8_t buckets[2 * limit];
        void clear() {
            n = 0;
            std::fill_n(buckets, 2 * limit, 0);
        }
        uint slot(uint x) const {
            uint i = (x * 2654435769u) >> 25;
            while (buckets[i] && values[buckets[i] - 1] != x)
                i = (i + 1) % (2 * limit);
            return i;
        }
        void add(uint x) {
            auto i = slot(x);
            if (!buckets[i]) {
                values[n] = x;
                buckets[i] = ++n;
            }
        }
        Mask lookup(uint x) const {
            auto i = buckets[slot(x)];
            return i ? Mask{1} << (i - 1) : 0;
        }
    };
    struct Layer {
        Domain domain;
        uint next;
        Mask rows[limit][width];
    };
    Layer layers[width];
    struct Choices { Mask live[width]; };
    uint n;
    size_t fuel;

    Mask solve(const Choices &input, uint i) {
        const auto &layer = layers[i];
        Mask options = input.live[i], sum = 0;
        if (i + 1 == n)
            return std::popcount(options);
        if (i + 2 == n) {
            if (!layer.next)
                return std::popcount(options) * std::popcount(input.live[i + 1]);
            for (; options; options &= options - 1)
                sum += std::popcount(input.live[i + 1] & layer.rows[std::countr_zero(options)][i + 1]);
            return sum;
        }
        if (!layer.next)
            return std::popcount(options) * solve(input, i + 1);
        const Mask *prev = nullptr;
        Mask last = 0;
        Choices child = input;
        for (; options && fuel; options &= options - 1) {
            --fuel;
            const Mask *r = layer.rows[std::countr_zero(options)];
            bool same = prev != nullptr;
            uint m = layer.next;
            while (m) {
                uint k = std::countr_zero(m);
                child.live[k] = input.live[k] & r[k];
                if (!child.live[k])
                    break;
                same = same && r[k] == prev[k];
                m &= m - 1;
            }
            if (!m) {
                if (!same)
                    last = solve(child, i + 1);
                prev = r;
                sum += last;
            }
        }
        return sum;
    }
};

} // namespace paracosm::safe_update
