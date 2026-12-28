// Build a local input cache from the unmodified graph reader.
// Rows include capacities so workers see the original vector growth policy.
#include "graph_storage/graph.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <iostream>
#include <stdexcept>

struct Pack : Graph {
    void invert() {
        // Validate the stored deletion stream against the original graph.
        // Mark each endpoint exactly once before compacting either vector.
        std::vector<std::vector<bool>> remove(NumVertices());
        for (const auto &e : updates_vec_) {
            if (e.type != 'e' || e.is_add || e.id1 == e.id2)
                throw std::runtime_error("expected loop-free edge deletions");
            auto mark = [&](uint x, uint y) {
                auto &ns = neighbors_.at(x);
                auto it = std::lower_bound(ns.begin(), ns.end(), y);
                if (it == ns.end() || *it != y)
                    throw std::runtime_error("deletion missing from graph");
                const size_t j = it - ns.begin();
                if (elabels_[x][j] != e.label)
                    throw std::runtime_error("edge label mismatch");
                if (remove[x].empty())
                    remove[x].resize(ns.size());
                if (remove[x][j])
                    throw std::runtime_error("duplicate deletion");
                remove[x][j] = true;
            };
            mark(e.id1, e.id2);
            mark(e.id2, e.id1);
        }
        for (uint x = 0; x < NumVertices(); ++x) {
            if (remove[x].empty())
                continue;
            auto &ns = neighbors_[x];
            auto &ls = elabels_[x];
            size_t n = 0;
            for (size_t i=0; i<ns.size(); ++i)
                if (!remove[x][i]) {
                    ns[n] = ns[i];
                    ls[n++] = ls[i];
                }
            ns.resize(n);
            ls.resize(n);
        }
        edge_count_ -= updates_vec_.size();
        std::reverse(updates_vec_.begin(), updates_vec_.end());
        for (auto &e : updates_vec_) e.is_add = true;
        std::cout << "Validated and reversed " << updates_vec_.size() << " deletions\n";
    }
    void save(const char *path) {
        auto f = fopen(path, "wb");
        if (!f) throw std::runtime_error("cannot write cache");
        auto write = [&](const uint *p, size_t n) {
            if (n && fwrite(p, sizeof(uint), n, f) != n) throw std::runtime_error("short write");
        };
        uint head[] = {0x53414645, NumVertices(), NumEdges(), NumVLabels(), NumELabels(),
                       static_cast<uint>(updates_vec_.size())};
        write(head, 6);
        write(vlabels_.data(), NumVertices());
        size_t arcs=0, loops=0, peak=0;
        for (size_t i = 0; i < NumVertices(); ++i) {
            auto &ns = neighbors_[i];
            auto &ls = elabels_[i];
            if (ns.size() != ls.size() || !std::is_sorted(ns.begin(), ns.end()))
                throw std::runtime_error("invalid adjacency row");
            uint h[] = {uint(ns.size()), uint(ns.capacity()), uint(ls.capacity())};
            write(h, 3);
            write(ns.data(), ns.size());
            write(ls.data(), ls.size());
            arcs += ns.size();
            peak = std::max(peak,ns.size());
            loops += std::count(ns.begin(), ns.end(), i);
        }
        if (arcs != 2ull * NumEdges()) throw std::runtime_error("edge count mismatch");
        size_t already=0;
        for (auto &e : updates_vec_) {
            if (e.type != 'e' || !e.is_add || e.id1==e.id2 || vlabels_.at(e.id1)==NOT_EXIST ||
                vlabels_.at(e.id2)==NOT_EXIST) throw std::runtime_error("unsupported update");
            auto &ns=neighbors_[e.id1];
            already+=std::binary_search(ns.begin(), ns.end(),e.id2);
            uint row[] = {e.id1,e.id2,e.label};
            write(row,3);
        }
        if (fclose(f)) throw std::runtime_error("cache close failed");
        std::cout << "cached vertices=" << NumVertices() << " base=" << NumEdges()
                  << " updates=" << updates_vec_.size() << " existing=" << already
                  << " vlabels=" << NumVLabels() << " elabels=" << NumELabels()
                  << " max_degree=" << peak << " loop_arcs=" << loops << std::endl;
    }
};
int main(int argc,char **argv) {
    if(argc!=5) return 2;
    Pack g;
    g.LoadFromFile(argv[1]);
    g.PrintMetaData();
    std::cout << std::flush;
    g.LoadUpdateStream(argv[2]);
    if (std::string(argv[4])=="inverse") g.invert();
    g.save(argv[3]);
}
