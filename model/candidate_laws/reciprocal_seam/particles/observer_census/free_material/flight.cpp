// Sharp readout contrasts on the sealed, undriven primary pass.
// Hold the entire schedule fixed. Carry a difference only when the recipients'
// own endpoint comparisons move it. No terminal contact is consulted.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Id = uint32_t;
using Count = uint64_t;
using Byte = uint8_t;
using Row = std::array<Byte, 48>;
using Triple = std::array<Id, 3>;
using Slots = std::array<Byte, 3>;
using Loads = std::array<int, 2>;

void check(bool ok, const char* error) {
    if (!ok) throw std::runtime_error(error);
}

template<class T>
std::vector<T> read(const std::string& path, Id n) {
    std::ifstream f(path, std::ios::binary);
    std::vector<T> data(n);
    f.read(reinterpret_cast<char*>(data.data()), size_t(n) * sizeof(T));
    check(f && f.peek() == EOF, "array length");
    return data;
}

struct Owner {
    Byte start, settled, offers;
    Slots receipt, rank;
};

std::vector<Owner> records(std::string dir, Id n) {
    std::ifstream f(dir+"rows.u8", std::ios::binary);
    std::vector<Owner> data(n);
    std::vector<Row> block(1u<<17);
    for (Id i=0; i<n;) {
        Id count=std::min(n-i,Id(block.size()));
        f.read(reinterpret_cast<char*>(block.data()),count*sizeof(Row));
        check(bool(f),"short material array");
        for (Id j=0; j<count; ++j,++i) {
            auto &r=block[j];
            check(r[0]<=2 && r[1]<=2,"sharp load");
            auto &o=data[i];
            o.start=r[0]; o.settled=r[1]; o.offers=r[7];
            for (Id s=0; s<3; ++s) {
                o.receipt[s]=r[4+s];
                check(r[9+2*s]==0 || r[4+s]==255,"unexpected depth width");
                o.rank[s]=r[8+2*s];
            }
        }
    }
    check(f.peek()==EOF,"long material array");
    return data;
}

Loads serve(int left,int right) {
    check(left>=0 && left<=2 && right>=0 && right<=2,"illegal input");
    if ((left==0 && right==2) || (left==2 && right==0)) return {1,1};
    return {left,right};
}

struct Summary {
    std::array<Count,256> internal{}, censored{}, confirmed{};
    Count returns=0, to_single=0, confirmed_single=0, unformed=0, one_sided=0;
    Id longest=0, longest_confirmed=0, first_still=0;
    int best=0, best_confirmed=0;
    bool found_still=false;

    void print(int sign, int initial) const {
        for (int d=0; d<256; ++d)
            if (internal[d]+censored[d])
                std::cout<<"H "<<sign<<' '<<initial<<' '<<d<<' '<<internal[d]<<' '<<censored[d]<<' '<<confirmed[d]<<'\n';
        std::cout<<"C "<<sign<<' '<<initial<<' '<<returns<<' '<<to_single<<' '<<confirmed_single<<' '<<unformed<<' '<<one_sided<<'\n';
        if (best) std::cout<<"M "<<sign<<' '<<initial<<' '<<longest<<' '<<best<<'\n';
        if (best_confirmed) std::cout<<"W "<<sign<<' '<<initial<<' '<<longest_confirmed<<' '<<best_confirmed<<'\n';
        if (found_still) std::cout<<"S "<<sign<<' '<<initial<<' '<<first_still<<" 0\n";
    }
};

int main(int argc,char**argv) try {
    check(argc==3,"flight MATERIAL OWNER_COUNT");
    std::string dir=std::string(argv[1])+"/";
    Id n=std::stoul(argv[2]);
    auto core=read<Byte>(dir+"core-mask.u8",n);
    auto graph=read<Triple>(dir+"neighbors.u32",n);
    auto back=read<Slots>(dir+"reverse.u8",n);
    auto owners=records(dir,n);
    std::array<Count,3> initial{};
    Count strict=0, quiet=0, declined=0, newly_open=0, one_sided=0, closed=0;
    Id first_open=0, first_port=0;
    // Conditional response if service is applied anew after a local change.
    // This is a test of the completed service map, not another booked pass.
    Count possible[2][4] = {};
    for (Id x=0; x<n; ++x) if(core[x]){
        auto &r=owners[x];
        ++initial[r.start];
        Slots order={0,1,2};
        std::sort(order.begin(),order.end(),[&](int a,int b){return r.rank[a]<r.rank[b];});
        int current=r.start, last=0;
        int vacancy=0, doubled=0;
        for (auto s:order) {
            Id y=graph[x][s],t=back[x][s];
            check(y<n && t<3 && graph[y][t]==x && back[y][t]==s,"reciprocity");
            auto &z=owners[y];
            int code=r.receipt[s], other=z.receipt[t], depth=r.rank[s];
            bool admitted=(r.offers & (1<<s)) && (z.offers & (1<<t));
            check(code!=255 && (code&3)==((other>>2)&3) && (other&3)==((code>>2)&3)
                  && (code>>4)==(other>>4) && z.rank[t]==depth,"endpoint facts");
            check(admitted==(depth!=0) && admitted==((code>>4)!=3),"enrollment");
            if (admitted) {
                check(depth>last && current==(code&3),"local input replay");
                int peer=(code>>2)&3;
                auto post=serve(current,peer);
                check((code>>4)==(post[0]!=current),"wrong guard");
                current=post[0]; last=depth;
            }
            if (!core[y]) {++one_sided;continue;}
            if (admitted && r.settled==1){
                vacancy+=(z.settled==0); doubled+=(z.settled==2);
            }
            if (x>y) continue;
            bool still_enabled=serve(r.settled,z.settled)[0]!=r.settled;
            if (admitted){
                check(!still_enabled,"residual enabled enrolled contact");
                if ((code>>4)==1) ++strict; else ++quiet;
            }else{
                ++declined;
                if (still_enabled) {
                    if (!newly_open) {first_open=x;first_port=s;}
                    ++newly_open;
                }
            }
        }
        check(current==r.settled,"wrong settled load");
        if (r.settled>0) ++possible[0][doubled];
        if (r.settled<2) ++possible[1][vacancy];
        ++closed;
    }
    std::cout<<"A "<<closed<<' '<<initial[0]<<' '<<initial[1]<<' '<<initial[2]<<' '<<strict<<' '<<quiet<<' '
             <<declined<<' '<<one_sided<<' '<<newly_open<<' '<<first_open<<' '<<first_port<<std::endl;
    for (int d=0; d<=3; ++d)
        std::cout<<"P "<<d<<' '<<possible[0][d]<<' '<<possible[1][d]<<'\n';
    std::array<std::array<Summary,3>,2> all{};
    for (Id origin=0;origin<n;++origin) if (core[origin]) {
        int initial_load=owners[origin].start;
        for (int sign:{-1,1}){
            if (initial_load+sign<0 || initial_load+sign>2)continue;
            auto &sum=all[sign>0][initial_load];
            int transfers=0,last=0;
            Id home=origin;
            bool later=false, one_ended=false;
            while(core[home]){
                auto &r=owners[home];
                int rank=256,slot=-1;
                for (int s=0;s<3;++s){
                    int next=r.rank[s];
                    if (next>last && next<rank) {rank=next;slot=s;}
                }
                if (slot<0) break;
                Id peer=graph[home][slot];
                one_ended |= !core[peer];
                int code=r.receipt[slot],a=code&3,b=(code>>2)&3;
                Loads raw=serve(a,b), trial=serve(a+sign,b);
                int d=trial[0]-raw[0],e=trial[1]-raw[1];
                check((d==sign && !e)||(e==sign && !d),"lost or split sharp contrast");
                last=rank;
                if (e) {
                    ++transfers;home=peer;later=false;
                }else if(core[peer])later=true;
            }
            if (one_ended)++sum.one_sided;
            if (!core[home]) {++sum.censored[transfers]; continue;}
            ++sum.internal[transfers];
            int final_base=owners[home].settled;
            check(final_base+sign>=0 && final_base+sign<=2,"invalid final difference");
            if (transfers==0) {
                if (!sum.found_still && later) {sum.first_still=origin;sum.found_still=true;}
                continue;
            }
            if (later)++sum.confirmed[transfers];
            if (home==origin)++sum.returns;
            if (final_base+sign==1){++sum.to_single;if(later)++sum.confirmed_single;}
            if (owners[home].start==owners[home].settled) ++sum.unformed;
            if (transfers>sum.best) {sum.best=transfers;sum.longest=origin;}
            if (later && transfers>sum.best_confirmed) {
                sum.best_confirmed=transfers;sum.longest_confirmed=origin;
            }
        }
    }
    for (int init=0;init<=2;++init)
        for (int sign:{-1,1})
            if (init+sign>=0 && init+sign<=2) all[sign>0][init].print(sign,init);
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';return 1;
}
