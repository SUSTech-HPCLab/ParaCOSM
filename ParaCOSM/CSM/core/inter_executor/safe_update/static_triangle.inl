// Included in Quotient. When a triangle is immutable and all changing
// subtrees meet it at one vertex, marginalize its other two roles once.
// Only the marginal at the attachment participates in later updates.
void markFolded(Tree &tree, const EdgeRuns &types) const {
    for (uint i = 0; i < tree.size; ++i)
        if (tree.nodes[i].factor || tree.nodes[i].bridge)
            return;
    const auto x = tree.path[0], y = tree.path[1], z = tree.path[2];
    if (tree.open || z == limit || tree.path[3] != limit ||
        (tree.replay & ((1u << tree.edge(x, y)) | (1u << tree.edge(x, z)) | (1u << tree.edge(y, z)))))
        return;
    uint varying = 0;
    for (uint j = 0; j < tree.size; ++j) {
        uint i = tree.order[j];
        const auto &node = tree.nodes[i];
        if (node.required)
            varying |= 1u << i;
        if (node.parent != limit && ((varying & (1u << i)) ||
                                     (types.changing & (1u << node.up))))
            varying |= 1u << node.parent;
    }
    varying &= tree.core;
    if (std::popcount(varying) > 1)
        return;
    uint anchor = std::countr_zero(varying ? varying : tree.core);
    if (columns[tree.nodes[anchor].column].vertices.size() > (1u << 18))
        return;
    uint folded = tree.core ^ (1u << anchor);
    for (uint j = tree.size; j; --j) {
        uint i = tree.order[j - 1];
        if (folded & (1u << i))
            folded |= tree.nodes[i].children;
    }
    tree.anchor = anchor;
    tree.folded = folded;
}

bool foldTriangle(Tree &tree, const View &rows, const Delta &delta) const {
    const auto anchor = tree.anchor, folded = tree.folded;
    auto column = [&](uint i) -> const Column & { return columns[tree.nodes[i].column]; };
    // Evaluate the two immutable hanging trees by gathering from
    // child rows in postorder. A unit leaf needs no materialized array.
    std::array<std::vector<Wide>, limit> weights;
    auto value = [&](uint i, uint x) -> Wide {
        return weights[i].empty() ? 1 : weights[i][column(i).id[x]];
    };
    size_t budget = 1u << 25;
    for (uint j = 0; j < tree.size; ++j) {
        uint i = tree.order[j];
        const auto &node = tree.nodes[i];
        if (!(folded & (1u << i)) || !node.children)
            continue;
        const auto &vertices = column(i).vertices;
        weights[i].resize(vertices.size());
        for (size_t k = 0; k < vertices.size(); ++k) {
            uint x = vertices[k];
            if ((rows.masks[x] & node.roles) != node.roles)
                continue;
            Wide product = 1;
            for (uint m = node.children; m; m &= m - 1) {
                uint c = std::countr_zero(m);
                const auto &child = tree.nodes[c];
                auto list = rows.neighbors(x, child.up);
                if (list.size() > budget)
                    return false;
                budget -= list.size();
                Wide sum = 0;
                for (uint y : list)
                    if ((rows.masks[y] & child.roles) == child.roles)
                        sum += value(c, y);
                product *= sum;
            }
            weights[i][k] = product;
        }
    }

    const auto a = tree.path[0], b = tree.path[1], z = tree.path[2];
    uint slot = tree.edge(a, b);
    std::vector<Wide> marginal(column(anchor).vertices.size());
    if (!possiblePairs(tree, rows, delta, z, [&](uint x, uint y, uint pivot) {
        auto direct = rows.neighbors(x, slot);
        if (!std::binary_search(direct.begin(), direct.end(), y))
            return true;
        const uint v = anchor == a ? x : anchor == b ? y : pivot;
        marginal[column(anchor).id[v]] += value(a, x) * value(b, y) * value(z, pivot);
        return true;
    }))
        return false;
    tree.marginal = std::make_shared<const std::vector<Wide>>(std::move(marginal));
    return true;
}
