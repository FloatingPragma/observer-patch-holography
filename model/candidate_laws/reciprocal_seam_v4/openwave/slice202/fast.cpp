// Level 202 packed-key exploration confined by fast.py to a depth-16 patch.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>

using Key = std::uint32_t;
using Byte = std::uint8_t;
struct Link { Key id; int slot; };

Link peer(Key x, int j, int left=16) {
    if (!left) throw std::runtime_error("ancestor boundary crossed");
    int child = x & 3;
    Key p=x>>2, base=p<<2;
    if (child==3) return {base+Key((j+1)%3),1};
    if (j==1) return {base+3,(child+2)%3};
    auto q=peer(p,j==0?child:(child+2)%3,left-1);
    return {4*q.id+Key(j==0?(q.slot+1)%3:q.slot),j==0?2:0};
}

struct Map {
    std::vector<std::unique_ptr<Key[]>> pages;
    Map() : pages(65536) {}
    Key& operator[](Key x) {
        auto &p=pages[x>>16];
        if (!p) p=std::make_unique<Key[]>(65536);
        return p[x&65535];
    }
    template<class F> void sorted(const F &f) {
        for (Key hi=0;hi<65536;hi++) {
            const auto &p=pages[hi];
            if (!p) continue;
            for (Key lo=0;lo<65536;lo++)
                if (p[lo]) f((hi<<16)|lo,p[lo]);
        }
    }
};

int main() {
    Key centre,radius;
    if (!(std::cin>>centre>>radius) || radius>14048) return 1;
    int ports[2][3];
    for(auto &r:ports) for(int &v:r)
        if (!(std::cin>>v) || v<0 || v>=12) return 1;
    Map map;
    std::vector<Key> next, front{centre};
    map[centre]=1;
    for (Key r=1;r<=radius;r++) {
        next.clear();
        for (auto x:front) for (int s=0;s<3;s++) {
            auto y=peer(x,s).id;
            Key &seen=map[y];
            if(!seen) {
                seen=r+1;
                next.push_back(y);
            }
        }
        if(next.size()!=3*r) throw std::runtime_error("unexpected shell size");
        next.swap(front);
    }
    std::ofstream keys("keys",std::ios::binary),distance("distance",std::ios::binary),
                  labels("ports",std::ios::binary),neighbors("neighbors",std::ios::binary),
                  reverse("reverse",std::ios::binary);
    Key owners=0;
    map.sorted([&](Key x,Key &d) {
        char key[4];
        for (int j=0;j<4;j++) key[j]=char(x>>(24-8*j));
        keys.write(key,4);
        Key r=d-1;
        distance.write(reinterpret_cast<const char*>(&r),4);
        d=++owners;
        int orientation=0, angle=0;
        for (int j=0;j<16;j++,x>>=2) {
            int a=x&3;
            orientation^=a==3;
            angle+=a==3?2:a;
        }
        Byte p[3];
        for (int j=0;j<3;j++) p[j]=ports[orientation][(angle+j)%3];
        labels.write(reinterpret_cast<const char*>(p),3);
    });
    map.sorted([&](Key x,Key &) {
        Key to[3];
        Byte back[3];
        for (int j=0;j<3;j++) {
            auto b=peer(x,j);
            to[j]=map[b.id]-1;
            back[j]=Byte(b.slot);
        }
        neighbors.write(reinterpret_cast<const char*>(to),12);
        reverse.write(reinterpret_cast<const char*>(back),3);
    });
    for(auto file:{&keys,&distance,&labels,&neighbors,&reverse}) {
        file->close();
        if(!file->good()) return 2;
    }
    std::cout<<owners<<"\n";
}
