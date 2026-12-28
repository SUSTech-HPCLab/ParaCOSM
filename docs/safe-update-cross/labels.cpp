// Audit trusted, native-endian files produced by pack.cpp.
#include <algorithm>
#include <cstdint>
#include <fcntl.h>
#include <iostream>
#include <set>
#include <map>
#include <array>
#include <sys/mman.h>
#include <unistd.h>
#include <vector>

int main(int argc, char **argv) {
    std::cout << "ds,edge_label,base,base_vertices,max_base_degree,updates,update_vertices,max_update_degree\n";
    for (int i = 1; i < argc; ++i) {
        int fd = open(("exp/" + std::string(argv[i]) + ".bin").c_str(), O_RDONLY);
        if (fd < 0) return 2;
        auto size = lseek(fd, 0, SEEK_END);
        auto start = static_cast<const uint32_t*>(mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0));
        close(fd);
        if (start == MAP_FAILED || start[0] != 0x53414645) return 3;
        const uint32_t n = start[1], edges = start[2], count = start[5];
        auto p = start + 6 + n;
        using Stats = std::array<uint64_t,6>;
        std::map<uint32_t, Stats> totals;
        std::vector<unsigned> freq(start[4]);
        for (uint32_t v=0; v<n; ++v) {
            uint32_t len = *p;
            p += 3+len;
            for (uint32_t j=0; j<len; ++j) ++freq[p[j]];
            for (uint32_t j=0; j<len; ++j) {
                auto &k=freq[*p];
                if (k) {
                    auto &r=totals[*p];
                    r[0]+=k;
                    r[1]++;
                    r[2]=std::max<uint64_t>(r[2], k);
                    k=0;
                }
                ++p;
            }
        }
        std::vector<uint64_t> updates;
        for(uint32_t j=0; j<count; ++j,p+=3) {
            ++totals[p[2]][3];
            for(int d=0;d<2;++d)
                updates.push_back((uint64_t(p[2])<<32) | p[d]);
        }
        if(size_t(size)!=size_t(p-start)*sizeof(*p)) return 4;
        std::sort(updates.begin(),updates.end());
        for(size_t a=0,b; a<updates.size(); a=b) {
            b=a+1;
            while(b<updates.size() && updates[b]==updates[a]) ++b;
            auto &r=totals[updates[a]>>32];
            r[4]++;
            r[5]=std::max<uint64_t>(r[5],b-a);
        }
        for(auto [label,r]:totals) {
            r[0]/=2;
            std::cout<<argv[i]<<','<<label;
            for(auto x:r) std::cout<<','<<x;
            std::cout<<'\n';
        }
        munmap(const_cast<uint32_t*>(start), size);
    }
}
