// Included in Eliminate. A chain of degree-two vertices returning to
// its boundary can be contracted without either global path table.
// For each boundary value, accumulate one arm by meeting vertex and
// probe it with the other. Each block has a private scratch array.
struct Arm {
    uint root, first, second, meet;
};
template <class Emit> void walk(Arm side, uint x, Emit emit) const {
    each(side.root, side.first, x, [&](uint y, Wide xy) {
        Wide f = xy * value(side.first, y);
        if (!f)
            return;
        if (side.second == limit) {
            each(side.first, side.meet, y, [&](uint z, Wide yz) { emit(z, f * yz); });
            return;
        }
        each(side.first, side.second, y, [&](uint z, Wide yz) {
            Wide g = f * yz * value(side.second, z);
            if (g)
                each(side.second, side.meet, z, [&](uint w, Wide zw) { emit(w, g * zw); });
        });
    });
}

bool stream(Arm left, Arm right, size_t parts) {
    const uint a = left.root;
    if (weight[a].empty()) {
        if (!reserve(size(a) * sizeof(Wide)))
            return false;
        weight[a].assign(size(a), 1);
    }
    const size_t count = size(left.meet);
    parts = std::min(parts, budget / std::max<size_t>(1, count * sizeof(Wide)));
    if (!parts)
        return false;
    const size_t bytes = parts * count * sizeof(Wide);
    reserve(bytes);
    tiles += parts;
#pragma omp taskloop grainsize(1)
    for (size_t p = 0; p < parts; ++p) {
        std::vector<Wide> sums(count);
        for (size_t k = p * size(a) / parts; k < (p + 1) * size(a) / parts; ++k) {
            auto x = col(a).vertices[k];
            if (!valid(a, x))
                continue;
            auto index = col(left.meet).id.get();
            walk(left, x, [&](uint z, Wide f) { sums[index[z]] += f; });
            Wide sum = 0;
            walk(right, x, [&](uint z, Wide f) { sum += sums[index[z]] * value(left.meet, z) * f; });
            weight[a][k] *= sum;
            walk(left, x, [&](uint z, Wide) { sums[index[z]] = 0; });
        }
    }
    budget += bytes;
    return true;
}

// On a small separator, carry the whole boundary vector along the
// chain. The two live arrays are recycled at each elimination. A
// single high-degree boundary vertex no longer owns a serial walk.
bool condition(const uint *chain, uint length) {
    const uint root = chain[0];
    const size_t n = size(root);
    if (!n || n > 16)
        return false;
    size_t peak = 0;
    for (uint j = 1; j < length; ++j)
        peak = std::max(peak, size(chain[j]) + (j > 1 ? size(chain[j - 1]) : 0));
    size_t bytes = peak * n * sizeof(Wide);
    if (budget < bytes + (weight[root].empty() ? n * sizeof(Wide) : 0))
        return false;
    if (weight[root].empty()) {
        reserve(n * sizeof(Wide));
        weight[root].assign(n, 1);
    }
    reserve(bytes);
    std::vector<Wide> prev;
    for (uint j = 1; j < length; ++j) {
        const uint i = chain[j], p = chain[j - 1];
        std::vector<Wide> next(size(i) * n);
        blocks(i, [&](size_t k, uint x) {
            auto *dst = next.data() + k * n;
            each(i, p, x, [&](uint y, Wide xy) {
                size_t l = col(p).id[y];
                if (p == root) {
                    dst[l] += xy;
                } else {
                    const auto *src = prev.data() + l * n;
                    for (size_t t = 0; t < n; ++t)
                        dst[t] += xy * src[t];
                }
            });
            if (!weight[i].empty())
                for (size_t t = 0; t < n; ++t)
                    dst[t] *= weight[i][k];
        });
        prev = std::move(next);
    }
    const uint last = chain[length - 1];
    blocks(root, [&](size_t k, uint x) {
        Wide sum = 0;
        each(root, last, x, [&](uint y, Wide xy) { sum += xy * prev[col(last).id[y] * n + k]; });
        weight[root][k] *= sum;
    });
    budget += bytes;
    return true;
}

// Bound length on both sides. Longer cycles first need a sparse fill.
// Use estimates only for plan selection, always sum the complete rows.
bool contractLoop() {
    uint chain[limit + 1];
    for (uint a = 0; a < tree.size; ++a) {
        for (uint m = adjacent[a] & pending; m; m &= m - 1) {
            chain[0] = a;
            uint i = std::countr_zero(m), length = 1;
            while (length <= limit && (pending & (1u << i)) && std::popcount(adjacent[i]) == 2) {
                const uint next = std::countr_zero(adjacent[i] ^ (1u << chain[length - 1]));
                chain[length++] = i;
                i = next;
                if (i == a)
                    break;
            }
            if (i != a || length < 4)
                continue;
            if (condition(chain, length)) {
                for (uint j = 1; j < length; ++j)
                    remove(chain[j]);
                return true;
            }
            if (length > 6)
                continue;
            Arm left{}, right{};
            size_t best = SIZE_MAX;
            for (uint split = 2; split <= 3 && split + 2 <= length; ++split) {
                if (length - split > 3)
                    continue;
                Arm l{a, chain[1], split == 2 ? limit : chain[2], chain[split]};
                Arm r{a, chain[length - 1], length - split == 2 ? limit : chain[length - 2], chain[split]};
                size_t bytes = size(l.meet) * sizeof(Wide);
                if (bytes > budget)
                    continue;
                auto predict = [&](Arm arm) {
                    size_t touches = 0;
                    const size_t samples = std::min<size_t>(64, size(a));
                    for (size_t k = 0; k < samples; ++k) {
                        uint x = col(a).vertices[k * size(a) / samples];
                        if (valid(a, x))
                            walk(arm, x, [&](uint, Wide) { ++touches; });
                        if (touches > (1u << 18))
                            return size_t{1} << 34;
                    }
                    return touches * size(a) / std::max<size_t>(1, samples);
                };
                size_t one = predict(l), two = predict(r);
                if (two < one)
                    std::swap(l, r);
                size_t score = one + two + std::min(one, two) + bytes / sizeof(Wide);
                if (score < best) {
                    best = score;
                    left = l;
                    right = r;
                }
            }
            if (best > (size_t{1} << 30))
                continue;
            if (!stream(left, right, omp_get_num_threads()))
                return false;
            for (uint j = 1; j < length; ++j)
                remove(chain[j]);
            return true;
        }
    }
    return false;
}
