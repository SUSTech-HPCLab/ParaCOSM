// Audit trusted, native-endian files produced by pack.cpp.
#include <algorithm>
#include <cstdint>
#include <fcntl.h>
#include <iostream>
#include <set>
#include <sys/mman.h>
#include <unistd.h>
#include <vector>

int main(int argc, char **argv) {
    std::cout << "ds,slots,vertices,base,updates,distinct_updates,existing,vlabels,elabels,update_labels,max_degree\n";
    for (int i = 1; i < argc; ++i) {
        int fd = open(("exp/" + std::string(argv[i]) + ".bin").c_str(), O_RDONLY);
        if (fd < 0) return 2;
        auto size = lseek(fd, 0, SEEK_END);
        auto start = static_cast<const uint32_t*>(mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0));
        close(fd);
        if (start == MAP_FAILED || start[0] != 0x53414645) return 3;
        const uint32_t n = start[1], edges = start[2], count = start[5];
        auto p = start + 6;
        std::set<uint32_t> vl, el, ul;
        uint32_t vertices = 0, peak = 0;
        for (uint32_t v = 0; v < n; ++v, ++p) {
            if (*p == UINT32_MAX) continue;
            vl.insert(*p);
            ++vertices;
        }
        std::vector<const uint32_t*> rows(n);
        for (auto &row : rows) {
            row = p;
            uint32_t length = *p;
            peak = std::max(peak, length);
            p += 3 + length;
            for (uint32_t j = 0; j < length; ++j) el.insert(*p++);
        }
        std::vector<uint64_t> pairs(count);
        size_t existing = 0;
        for (auto &pair : pairs) {
            uint32_t a = *p++, b = *p++;
            ul.insert(*p);
            el.insert(*p++);
            auto begin = rows[a] + 3;
            existing += std::binary_search(begin, begin + *rows[a], b);
            pair = (uint64_t(std::min(a, b)) << 32) | std::max(a, b);
        }
        if (size_t(size) != size_t(p - start) * sizeof(*p)) return 4;
        std::sort(pairs.begin(), pairs.end());
        auto distinct = std::unique(pairs.begin(), pairs.end()) - pairs.begin();
        std::cout << argv[i] << ',' << n << ',' << vertices << ',' << edges << ',' << count << ',' << distinct
                  << ',' << existing << ',' << vl.size() << ',' << el.size() << ',' << ul.size() << ',' << peak << '\n';
        munmap(const_cast<uint32_t*>(start), size);
    }
}
