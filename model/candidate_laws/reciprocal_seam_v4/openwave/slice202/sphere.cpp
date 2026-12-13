// Run the archived, unmodified settlement on overlapping patches of a closed sphere.
// Retain disjoint interiors only. Require a dependency certificate for each
// possible writer to each interior record, then check the whole-sphere digest.
#define main reference_main
#include "coupled/coupled_run.cpp"
#undef main
#include <thread>
#include <atomic>
#include <unordered_map>

int main(int argc, char **argv) {
    if (argc != 7) throw std::runtime_error("DIR TABLE OWNERS TILE RINGS THREADS");
    std::string dir=std::string(argv[1])+"/";
    Table table(argv[2]);
    Id n=std::stoul(argv[3]), size=std::stoul(argv[4]), rings=std::stoul(argv[5]), jobs=std::stoul(argv[6]);
    if(!n || !size || n%size || !jobs || rings<2) return 2;
    auto nb=static_cast<const Neighbours*>(mapped(dir+"neighbors.u32",Key(n)*12));
    auto back=static_cast<const Byte*>(mapped(dir+"reverse.u8",Key(n)*3));
    auto labels=static_cast<const Byte*>(mapped(dir+"ports.u8",Key(n)*3));
    auto dst=static_cast<Byte*>(mapped(dir+"rows.u8",Key(n)*width,true));
    std::atomic<Id> next{0}, done{0};
    auto compute=[&]() {
        for(;;) {
            Id tile=next++;
            if(tile>=n/size) return;
            Id start=tile*size, end=start+size;
            auto interior=[&](Id x){return x>=start && x<end;};
            std::unordered_map<Id,Id> outer;
            std::vector<Id> front(size),pending;
            std::iota(front.begin(),front.end(),start);
            for(Id depth=1;depth<=rings;++depth) {
                pending.clear();
                for(Id x:front) for(Id y:nb[x]) {
                    if(y>=n) throw std::runtime_error("incomplete sphere");
                    if(!interior(y) && outer.emplace(y,missing).second) pending.push_back(y);
                }
                pending.swap(front);
            }
            std::vector<Key> keys;
            for(auto x:outer) keys.push_back(x.first);
            std::sort(keys.begin(),keys.end());
            Id offset=std::lower_bound(keys.begin(),keys.end(),start)-keys.begin();
            keys.insert(keys.begin()+offset,size,0);
            std::iota(keys.begin()+offset,keys.begin()+offset+size,Key(start));
            Id m=keys.size();
            for(Id i=0;i<m;++i) if(!interior(keys[i])) outer.at(keys[i])=i;
            std::vector<Neighbours> graph(m);
            std::vector<Byte> reverse(3*m),ports(3*m),mask(m),rows(Key(m)*width);
            for(Id i=0;i<m;++i) {
                Id x=keys[i];
                for(Id s=0;s<3;++s) {
                    Id y=nb[x][s];
                    if(interior(y)) graph[i][s]=offset+(y-start);
                    else {
                        auto f=outer.find(y);
                        graph[i][s]=f==outer.end()?missing:f->second;
                    }
                    reverse[3*i+s]=back[3*Key(x)+s];
                    ports[3*i+s]=labels[3*Key(x)+s];
                    // The last copy pass can write to a neighbour or held partner.
                    if(interior(y)) mask[i]=1;
                }
                if(interior(x)) mask[i]=1;
            }
            Run r(m,2026120113,graph.data(),reverse.data(),ports.data(),mask.data(),keys.data(),rows.data(),table);
            r.initialize(); r.settle(); r.acquire();
            std::memcpy(dst+Key(start)*width,r.row(offset),Key(size)*width);
            Id completed=++done;
            if(!(completed%128) || completed==n/size) std::cerr<<"Certified tiles "<<completed<<"/"<<n/size<<std::endl;
        }
    };
    std::vector<std::thread> pool;
    for(Id j=0;j<jobs;++j) pool.emplace_back(compute);
    for(auto &t:pool) t.join();
    if(done!=n/size || msync(dst,Key(n)*width,MS_SYNC)) return 3;
    return 0;
}
