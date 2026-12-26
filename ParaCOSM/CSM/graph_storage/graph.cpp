#include <algorithm>
#include <charconv>
#include <memory>
#include <fstream>
#include <iostream>
#include <queue>
#include <sstream>
#include <tuple>
#include <vector>
#include "utils/types.h"
#include "utils/utils.h"
#include "graph_storage/graph.h"

Graph::Graph()
: edge_count_(0)
, vlabel_count_(0)
, elabel_count_(0)
, neighbors_{}
, elabels_{}
, updates_{}
, updates_vec_{}
, vlabels_{}
{}

void Graph::AddVertex(uint id, uint label)
{
    if (id >= vlabels_.size())
    {
        vlabels_.resize(id + 1, NOT_EXIST);
        vlabels_[id] = label;
        neighbors_.resize(id + 1);
        elabels_.resize(id + 1);
    }
    else if (vlabels_[id] == NOT_EXIST)
    {
        vlabels_[id] = label;
    }
    
    vlabel_count_ = std::max(vlabel_count_, label + 1);
    // print graph
    /*std::cout << "labels: ";
    for (uint i = 0; i < vlabels_.size(); i++)
    {
        std::cout << i << ":" << vlabels_[i] << " (";
        for (uint j = 0; j < neighbors_[i].size(); j++)
        {
            std::cout << neighbors_[i][j] << ":" << elabels_[i][j] << " ";
        }
        std::cout << ")" << std::endl;
    }*/
}

void Graph::RemoveVertex(uint id)
{
    vlabels_[id] = NOT_EXIST;
    neighbors_[id].clear();
    elabels_[id].clear();
}

void Graph::AddEdge(uint v1, uint v2, uint label)
{
    // Average using time: 1000ns
    // // comsuming:
    // // 先处理 v1 和 v2 的边
    auto lower = std::lower_bound(neighbors_[v1].begin(), neighbors_[v1].end(), v2);
    if (lower != neighbors_[v1].end() && *lower == v2) return;  // 如果已经存在边，直接返回
    
    // 插入 v1 -> v2
    size_t dis = std::distance(neighbors_[v1].begin(), lower);
    // to emplace?
    neighbors_[v1].emplace(lower, v2);
    elabels_[v1].emplace(elabels_[v1].begin() + dis, label);
    
    lower = std::lower_bound(neighbors_[v2].begin(), neighbors_[v2].end(), v1);
    dis = std::distance(neighbors_[v2].begin(), lower);
    neighbors_[v2].emplace(lower, v1);
    elabels_[v2].emplace(elabels_[v2].begin() + dis, label);

    edge_count_++;
    elabel_count_ = std::max(elabel_count_, label + 1);



    // print graph
    /*std::cout << "labels: ";
    for (uint i = 0; i < vlabels_.size(); i++)
    {
        std::cout << i << ":" << vlabels_[i] << " (";
        for (uint j = 0; j < neighbors_[i].size(); j++)
        {
            std::cout << neighbors_[i][j] << ":" << elabels_[i][j] << " ";
        }
        std::cout << ")" << std::endl;
    }*/
}

void Graph::RemoveEdge(uint v1, uint v2)
{
    auto lower = std::lower_bound(neighbors_[v1].begin(), neighbors_[v1].end(), v2);
    if (lower == neighbors_[v1].end() || *lower != v2)
    {
        std::cout << "deletion error" << std::endl;
        exit(-1);
    }
    neighbors_[v1].erase(lower);
    elabels_[v1].erase(elabels_[v1].begin() + std::distance(neighbors_[v1].begin(), lower));
    
    lower = std::lower_bound(neighbors_[v2].begin(), neighbors_[v2].end(), v1);
    if (lower == neighbors_[v2].end() || *lower != v1)
    {
        std::cout << "deletion error" << std::endl;
        exit(-1);
    }
    neighbors_[v2].erase(lower);
    elabels_[v2].erase(elabels_[v2].begin() + std::distance(neighbors_[v2].begin(), lower));

    edge_count_--;
}

uint Graph::GetVertexLabel(uint u) const
{
    return vlabels_[u];
}

const std::vector<uint>& Graph::GetNeighbors(uint v) const
{
    return neighbors_[v];
}

const std::vector<uint>& Graph::GetNeighborLabels(uint v) const
{
    return elabels_[v];
}

std::tuple<uint, uint, uint> Graph::GetEdgeLabel(uint v1, uint v2) const
{
    uint v1_label, v2_label, e_label;
    v1_label = GetVertexLabel(v1);
    v2_label = GetVertexLabel(v2);

    const std::vector<uint> *nbrs;
    const std::vector<uint> *elabel;
    uint other;
    if (GetDegree(v1) < GetDegree(v2))
    {
        nbrs = &GetNeighbors(v1);
        elabel = &elabels_[v1];
        other = v2;
    }
    else
    {
        nbrs = &GetNeighbors(v2);
        elabel = &elabels_[v2];
        other = v1;
    }
    
    long start = 0, end = nbrs->size() - 1, mid;
    while (start <= end)
    {
        mid = (start + end) / 2;
        if (nbrs->at(mid) < other)
        {
            start = mid + 1;
        }
        else if (nbrs->at(mid) > other)
        {
            end = mid - 1;
        }
        else
        {
            e_label = elabel->at(mid);
            return {v1_label, v2_label, e_label};
        }
    }
    return {v1_label, v2_label, -1};
}

uint Graph::GetDegree(uint v) const
{
    return neighbors_[v].size();
}

uint Graph::GetDiameter() const
{
    uint diameter = 0;
    for (uint i = 0u; i < NumVertices(); i++)
    if (GetVertexLabel(i) != NOT_EXIST)
    {
        std::queue<uint> bfs_queue;
        std::vector<bool> visited(NumVertices(), false);
        uint level = UINT_MAX;
        bfs_queue.push(i);
        visited[i] = true;
        while (!bfs_queue.empty())
        {
            level++;
            uint size = bfs_queue.size();
            for (uint j = 0u; j < size; j++)
            {
                uint front = bfs_queue.front();
                bfs_queue.pop();

                const auto& nbrs = GetNeighbors(front);
                for (const uint nbr: nbrs)
                {
                    if (!visited[nbr])
                    {
                        bfs_queue.push(nbr);
                        visited[nbr] = true;
                    }
                }
            }
        }
        if (level > diameter) diameter = level;
    }
    return diameter;
}

void Graph::LoadFromFile(const std::string &path)
{
    if (!io::file_exists(path.c_str()))
    {
        std::cout << "Failed to open: " << path << std::endl;
        exit(-1);
    }
    std::ifstream ifs(path);

    char type;
    while (ifs >> type)
    {
        if (type == 't')
        {
            char temp1;
            uint temp2;
            ifs >> temp1 >> temp2;
        }
        else if (type == 'v')
        {
            uint vertex_id, label;
            ifs >> vertex_id >> label;
            AddVertex(vertex_id, label);
        }
        else
        {
            uint from_id, to_id, label;
            ifs >> from_id >> to_id >> label;
            AddEdge(from_id, to_id, label);
        }
    }
    ifs.close();
}

void Graph::LoadUpdateStream(const std::string &path)
{
    if (!io::file_exists(path.c_str()))
    {
        std::cout << "Failed to open: " << path << std::endl;
        exit(-1);
    }
    std::ifstream ifs(path);

    // updates_.clear();
    updates_vec_.clear();
    // updates_.reserve(10000);
    updates_vec_.reserve(10000);


    std::string type;
    while (ifs >> type)
    {
        if (type == "v" || type == "-v")
        {
            uint vertex_id, label;
            ifs >> vertex_id >> label;
            updates_.emplace('v', type == "v", vertex_id, 0u, label);
            updates_vec_.emplace_back('v', type == "v", vertex_id, 0u, label);
        }
        else
        {
            uint from_id, to_id, label;
            ifs >> from_id >> to_id >> label;
            updates_.emplace('e', type == "e", from_id, to_id, label);
            updates_vec_.emplace_back('e', type == "e", from_id, to_id, label);
        }
    }
    ifs.close();
}

void Graph::PrintMetaData() const
{
    std::cout << "# vertices = " << NumVertices() <<
        "\n# edges = " << NumEdges() << std::endl;
}

// head/next link directed incidences in input order. Only the first endpoint
// writes inserted[i]. A duplicate leaves the old label and timestamp intact.
void Graph::InsertRow(uint v, const std::vector<uint>& head, const std::vector<uint>& next,
                      uint* timestamps, std::vector<uint8_t>& inserted) {
    auto& ids = neighbors_[v];
    auto& labels = elabels_[v];
    std::fill_n(timestamps, ids.size(), 0u);
    for (uint p = head[v]; p != UINT_MAX; p = next[p]) {
        const uint i = p / 2;
        const auto& e = updates_vec_[i];
        const uint other = p % 2 ? e.id1 : e.id2;
        const auto it = std::lower_bound(ids.begin(), ids.end(), other);
        if (it != ids.end() && *it == other) continue;
        const auto pos = it - ids.begin();
        ids.insert(it, other);
        labels.insert(labels.begin() + pos, e.label);
        std::move_backward(timestamps + pos, timestamps + ids.size() - 1, timestamps + ids.size());
        timestamps[pos] = i + 1;
        if (p % 2 == 0) inserted[i] = 1;
    }
}

// Bulk path for a fresh graph with dense vertex IDs followed by edge records.
// Leave the graph untouched on an unsupported file and use the normal loader.
bool Graph::TryLoadStaticGraph(const std::string& path, size_t threads) {
    if (NumVertices() || !threads) return false;
    std::ifstream file(path, std::ios::binary | std::ios::ate);
    const auto bytes = file.tellg();
    // Bound staging memory for very large files.
    if (bytes <= 0 || bytes > 512 * 1024 * 1024) return false;
    std::unique_ptr<char[]> text(new char[size_t(bytes)]);
    file.seekg(0);
    if (!file.read(text.get(), bytes)) return false;
    const char *p = text.get(), *end = p + bytes;
    auto spaces = [&] { while (p != end && *p <= ' ') ++p; };
    auto number = [&](uint& value) {
        spaces();
        auto r = std::from_chars(p, end, value);
        p = r.ptr;
        return r.ec == std::errc{} && value != UINT_MAX;
    };
    struct InputEdge { uint a, b, label; };
    std::vector<uint> vertices;
    std::vector<InputEdge> edges;
    edges.reserve(size_t(bytes)/18);
    uint vertex_labels = 0, edge_labels = 0;
    for (spaces(); p != end; spaces()) {
        const char type = *p++;
        uint a, b, label;
        if (!number(a) || !number(b)) return false;
        if (type == 'v' && a == vertices.size() && edges.empty()) {
            vertices.push_back(b);
            vertex_labels = std::max(vertex_labels, b+1);
        } else if (type == 'e' && a < vertices.size() && b < vertices.size() &&
                   a != b && number(label)) {
            edges.push_back({a,b,label});
            edge_labels = std::max(edge_labels, label+1);
        } else return false;
    }
    text.reset();
    // Counting sort by source, then sort each adjacency list independently.
    const size_t n = vertices.size();
    std::vector<uint> offsets(n+1);
    for (auto e : edges) {
        ++offsets[e.a+1];
        ++offsets[e.b+1];
    }
    for (size_t i = 0; i < n; ++i) offsets[i+1] += offsets[i];
    auto cursor = offsets;
    struct Entry { uint id, label; };
    std::unique_ptr<Entry[]> rows(new Entry[2*edges.size()]);
    for (auto e : edges) {
        rows[cursor[e.a]++] = {e.b, e.label};
        rows[cursor[e.b]++] = {e.a, e.label};
    }
    std::vector<std::vector<uint>> ids(n), labels(n);
    bool duplicate = false;
    #pragma omp parallel for num_threads(threads) schedule(static) reduction(||:duplicate)
    for (size_t i = 0; i < n; ++i) {
        Entry* first = rows.get()+offsets[i];
        Entry* last = rows.get()+offsets[i+1];
        std::sort(first, last, [](auto a, auto b) { return a.id < b.id; });
        // Leave room for streaming insertions without consulting the update stream.
        const size_t degree = last - first;
        const size_t capacity = degree ? degree + 2 + degree/4 : 0;
        ids[i].reserve(capacity);
        labels[i].reserve(capacity);
        for (auto it = first; it != last; ++it) {
            if (it != first && it[-1].id == it->id) duplicate = true;
            ids[i].push_back(it->id);
            labels[i].push_back(it->label);
        }
    }
    if (duplicate) return false;
    vlabels_.swap(vertices);
    neighbors_.swap(ids);
    elabels_.swap(labels);
    vlabel_count_ = vertex_labels;
    elabel_count_ = edge_labels;
    edge_count_ = edges.size();
    return true;
}
