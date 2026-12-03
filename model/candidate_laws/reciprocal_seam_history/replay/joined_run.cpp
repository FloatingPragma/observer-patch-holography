// Exact sharp-load projection of the finite joined-law grant programme.
// Compile: c++ -O3 -std=c++17 -fopenmp joined_run.cpp -o joined_run
#include <array>
#include <cerrno>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

using u8 = uint8_t;
using u32 = uint32_t;
using u64 = uint64_t;
constexpr u32 outside = UINT32_MAX;
constexpr unsigned row_width = 18;

static u64 mix(u64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
static u64 draw(u64 seed, u64 key, u64 domain) {
    return mix(seed ^ mix(key) ^ mix(domain));
}
static u8 load(u8 m) {
    unsigned level=m & 7;
    return level==0 ? 0 : (level==6 ? 2 : 1);
}
static unsigned code(unsigned before, unsigned status, bool high, unsigned round) {
    return before | (status << 2) | (unsigned(high) << 4) | (round << 5);
}
static void* filemap(const std::string &path, size_t bytes, bool output=false) {
    int flags = output ? O_RDWR|O_CREAT|O_EXCL : O_RDONLY;
    int fd=open(path.c_str(),flags,0644);
    if(fd<0) throw std::runtime_error(path+": "+strerror(errno));
    if(output && ftruncate(fd,bytes)) throw std::runtime_error("ftruncate "+path);
    struct stat s;
    if(fstat(fd,&s) || size_t(s.st_size)!=bytes) throw std::runtime_error("wrong byte size: "+path);
    void *p=mmap(nullptr,bytes,output ? PROT_READ|PROT_WRITE : PROT_READ,
                 output ? MAP_SHARED : MAP_PRIVATE,fd,0);
    close(fd);
    if(p==MAP_FAILED) throw std::runtime_error("mmap "+path);
    return p;
}

struct Run {
    u64 n,seed;
    const u32 *peer;
    const u8 *back,*ports,*color,*core;
    const u64 *keys;
    u8 *row;
    std::vector<u8> stock, votes;
    u64 key(u64 i) const { return keys ? keys[i] : i; }
    u8 *r(u64 i) const { return row+i*row_width; }

    void initialize() {
        // Separately prepare all twelve native ports as defined in SPEC.md.
        // These are the exact statistics of the enrolled material and coin read.
        #pragma omp parallel for schedule(static)
        for(u64 i=0;i<n;++i) {
            u8 *out=r(i); memset(out,255,row_width);
            u64 k=key(i);
            u64 random=draw(seed,k,1);
            for(u64 attempt=0; random<2; ++attempt)
                random=draw(seed,k,1024+attempt); // 2^64 mod 7 = 2
            u8 level=random % 7;
            u8 spin=draw(seed,k,3) & 3; // X,Y copies of prepared weak eigenstate
            if(level==4) spin |= 4; // plus-Z
            out[0]=level;
            out[1]=draw(seed,k,2) & 1;
            out[2]=255;
            stock[i]=level | (spin<<3);
            out[17]=color[3*i] | (color[3*i+1]<<2) | (color[3*i+2]<<4);
        }
    }
    void validate() const {
        u64 errors=0;
        #pragma omp parallel for reduction(+:errors) schedule(static)
        for(u64 i=0;i<n;++i) {
            unsigned cmask=0, pmask=0;
            for(unsigned a=0;a<3;++a) {
                auto at=3*i+a; auto j=peer[at]; auto b=back[at]; auto c=color[at];
                if(c>2 || ports[at]>=12) { ++errors; continue; }
                cmask|=1u<<c; pmask|=1u<<ports[at];
                if(j==outside) continue;
                if(j>=n || j==i || b>=3) { ++errors; continue; }
                auto rev=3*u64(j)+b;
                if(peer[rev]!=i || back[rev]!=a || color[rev]!=c ||
                   (keys && ((j>i)!=(key(j)>key(i)) || key(j)==key(i)))) ++errors;
            }
            if(cmask!=7 || __builtin_popcount(pmask)!=3) ++errors;
        }
        if(errors) throw std::runtime_error("native geometry reciprocity, sorted address or colouring errors: "+std::to_string(errors));
    }
    void choose(unsigned round) {
        #pragma omp parallel for schedule(static)
        for(u64 i=0;i<n;++i) {
            u8 *out=r(i);
            unsigned v=3,lowest=3;
            for(unsigned s=0;s<3;++s) {
                auto c=color[3*i+s];
                if(peer[3*i+s]==outside || out[3+s]!=255) continue;
                if(round==0 && c!=out[1]) continue;
                if(c<lowest) {lowest=c;v=s;}
            }
            votes[i]=v;
            unsigned shift=2*round;
            out[2]=(out[2]&~(3u<<shift))|(v<<shift);
        }
    }
    void service(unsigned stage, bool repeat) {
        // Every home port casts a vote before either side is allowed to mutate.
        // A successful edge owns BOTH stocks; no two threads write the same stock.
        #pragma omp parallel for schedule(static)
        for(u64 i=0;i<n;++i) {
            unsigned a=votes[i];
            if(a==3)continue;
            u64 at=3*i+a;
            auto j=peer[at]; unsigned b=back[at];
            if(j==outside || j<=i || votes[j]!=b)continue;
            auto ri=r(i), rj=r(j);
            u8 x=load(stock[i]), y=load(stock[j]);
            bool marked=repeat && (((ri[3+a]>>2)&3)==1);
            unsigned status=marked ? 2 : (unsigned((x==2&&y==0)||(x==0&&y==2)));
            if(status==1) {
                // Fresh weak singlet at the physical data collar. These private
                // words sample deferred measurements in three separate copies.
                // Upper and lower stocks carry complementary bits for each axis.
                u8 pauli=draw(seed,key(i),16+3*unsigned(repeat)+a)&7;
                stock[i]=4 | (pauli<<3);
                stock[j]=4 | ((pauli^7)<<3);
            }
            // The two stationary receipt readouts are local endpoint loads
            // after the echo, measured on the actual strict/quiet witness input.
            u8 witness_left=2,witness_right=0;
            if(status==0) {witness_left=0;witness_right=2;}
            unsigned base=repeat ? 6 : 3;
            ri[base+a]=code(x,status,witness_left==2,stage);
            rj[base+b]=code(y,status,witness_right==2,stage);
        }
    }
    void color_votes(unsigned c) {
        #pragma omp parallel for schedule(static)
        for(u64 i=0;i<n;++i) {
            unsigned slot=0;
            while(color[3*i+slot]!=c)++slot;
            votes[i]=peer[3*i+slot]==outside ? 3 : slot;
        }
    }
    void fly(unsigned c,unsigned column) {
        // Each colour is a true disjoint matching on the native federation.
        #pragma omp parallel for schedule(static)
        for(u64 i=0;i<n;++i) {
            unsigned a=0;
            while(color[3*i+a]!=c)++a;
            auto j=peer[3*i+a];
            if(j==outside) {r(i)[column]=255;continue;}
            if(j<=i)continue;
            std::swap(stock[i],stock[j]);
            r(i)[column]=load(stock[i]);r(j)[column]=load(stock[j]);
        }
    }
    void finish() {
        #pragma omp parallel for schedule(static)
        for(u64 i=0;i<n;++i) {
            unsigned level=stock[i]&7;
            auto out=r(i);
            unsigned sector=level==0 ? 0 : (level<=3 ? 1 : (level<=5 ? 2 : 3));
            out[16]=sector;
            out[15]=sector==2 ? stock[i]>>3 : 255;
        }
    }
    void summary(const std::string &path) const {
        unsigned long long counts[2][3]={}, sectors[4]={},votes_by_round[4]={};
        u64 core_count=0,rechecks=0;
        #pragma omp parallel for reduction(+:core_count,rechecks,counts,sectors,votes_by_round) schedule(static)
        for(u64 i=0;i<n;++i) {
            if(core && !core[i])continue;
            ++core_count;
            auto out=r(i);
            ++sectors[out[16]];
            for(unsigned s=0;s<3;++s) {
                bool real=peer[3*i+s]!=outside;
                for(unsigned arm=0;arm<2;++arm) {
                    auto entry=out[(arm?6:3)+s];
                    if(!real) {rechecks+=(entry!=255);continue;}
                    if(entry==255) {++rechecks;continue;}
                    unsigned status=(entry>>2)&3;
                    if(status>=3) {++rechecks;continue;}
                    ++counts[arm][status];
                    if(!arm)++votes_by_round[entry>>5];
                }
            }
        }
        if(rechecks) throw std::runtime_error("missing or invalid completion(s): "+std::to_string(rechecks));
        std::ofstream out(path);
        if(!out) throw std::runtime_error("can't write summary");
        out<<"{\n  \"owners_including_halo\":"<<n<<",\n  \"reported_owners\":"<<core_count
           <<",\n  \"row_bytes\":18,\n  \"seed\":"<<seed<<",\n  \"terminal_cut\":14,\n";
        out<<"  \"primary_endpoint_counts_quiet_strict_refused\":["<<counts[0][0]<<","<<counts[0][1]<<","<<counts[0][2]<<"],\n";
        out<<"  \"repeat_endpoint_counts_quiet_strict_refused\":["<<counts[1][0]<<","<<counts[1][1]<<","<<counts[1][2]<<"],\n";
        out<<"  \"primary_endpoint_completions_by_round\":["<<votes_by_round[0]<<","<<votes_by_round[1]<<","<<votes_by_round[2]<<","<<votes_by_round[3]<<"],\n";
        out<<"  \"terminal_counts_vacant_colour_weak_double\":["<<sectors[0]<<","<<sectors[1]<<","<<sectors[2]<<","<<sectors[3]<<"]\n}\n";
    }
};

int main(int argc,char **argv) try {
    if((argc-1)%2) throw std::runtime_error("use --flag value pairs");
    std::map<std::string,std::string> args;
    for(int a=1;a<argc;a+=2) if(!args.emplace(argv[a],argv[a+1]).second)throw std::runtime_error("duplicate flag");
    u64 n=std::stoull(args.at("--owners"));
    if(!n || n>UINT32_MAX)throw std::runtime_error("unsupported owner count");
    auto raw=[&](std::string flag,u64 size){return filemap(args.at(flag),size);};
    auto *keys=args.at("--keys")=="implicit"?nullptr:(u64*)raw("--keys",8*n);
    auto *core=args.count("--core-mask")?(u8*)raw("--core-mask",n):nullptr;
    Run run{n,std::stoull(args.at("--seed")),(u32*)raw("--neighbors",12*n),
            (u8*)raw("--reverse",3*n),(u8*)raw("--ports",3*n),(u8*)raw("--colors",3*n),
            core,keys,(u8*)filemap(args.at("--rows"),row_width*n,true),
            std::vector<u8>(n),std::vector<u8>(n)};
    run.validate();
    run.initialize();
    for(unsigned round=0;round<4;++round){run.choose(round);run.service(round,false);}
    for(unsigned c=0;c<3;++c)run.fly(c,9+c);
    for(unsigned c=0;c<3;++c){run.color_votes(c);run.service(c,true);}
    for(unsigned c=0;c<3;++c)run.fly(c,12+c);
    run.finish();
    run.summary(args.at("--summary"));
    if(msync(run.row,row_width*n,MS_SYNC))throw std::runtime_error("flush rows failed");
    return 0;
} catch(const std::exception &e) {std::cerr<<"joined_run: "<<e.what()<<"\n";return 1;}
