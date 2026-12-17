// Coupled Reciprocal Seam: full sealed batch on the native federation,
// followed by registered generator/readback assays with a routed original stock.
#include "boundary_closure.hpp"
#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

using Byte=uint8_t;
using Id=uint32_t;
using Key=uint64_t;
using Neighbours=std::array<Id,3>;
constexpr Id missing=UINT32_MAX;
constexpr unsigned width=48;
constexpr double pi=3.1415926535897932384626433832795;
Key mix(Key x) {
    x=(x^(x>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    x=(x^(x>>27))*UINT64_C(0x94d049bb133111eb);
    return x^(x>>31);
}
Key random_word(Key seed, Key id, Key stream) {
    return mix(seed ^ mix(id+UINT64_C(0x9e3779b97f4a7c15)) ^ mix(stream+UINT64_C(0xd1b54a32d192ed03)));
}
unsigned choice(Key seed, Key id, Key stream, unsigned bound) {
    // Exact rejection sampling from the discrete word model.
    Key floor=static_cast<Key>(-Key(bound))%bound;
    for (Key k=0;;++k) {
        Key word=random_word(seed,id,stream+k*4096);
        if(word>=floor)return word%bound;
    }
}
bool outcome(Key seed,Key id,Key stream,double probability) {
    if(!(probability>=-1e-11 && probability<=1+1e-11))throw std::runtime_error("nonphysical read probability");
    double uniform=(random_word(seed,id,stream)>>11)*0x1.0p-53;
    return uniform<std::max(0.0,std::min(1.0,probability));
}
void* mapped(const std::string &file, Key bytes, bool create=false) {
    int fd=open(file.c_str(),create ? O_CREAT|O_EXCL|O_RDWR : O_RDONLY,0644);
    if(fd<0)throw std::runtime_error(file+": "+strerror(errno));
    if(create&&ftruncate(fd,bytes))throw std::runtime_error("truncate "+file);
    struct stat st;
    if(fstat(fd,&st)||Key(st.st_size)!=bytes)throw std::runtime_error("size mismatch "+file);
    void* ptr=mmap(nullptr,bytes,create?PROT_READ|PROT_WRITE:PROT_READ,create?MAP_SHARED:MAP_PRIVATE,fd,0);
    close(fd);
    if(ptr==MAP_FAILED)throw std::runtime_error("mmap "+file);
    return ptr;
}
void store16(Byte *p,unsigned v) {if(v>=65535)throw std::runtime_error("depth overflow");p[0]=v&255;p[1]=v>>8;}
void store64(Byte *p,Key v) {for(unsigned k=0;k<8;++k)p[k]=(v>>(8*k))&255;}
struct Table {
    std::array<Byte,20736> frame;
    std::array<Byte,3600> product;
    std::array<Byte,60> inverse;
    std::array<Byte,120> length;
    std::array<Byte,1440> permutation;
    std::vector<double> probabilities, correlations;
    explicit Table(const std::string& filename):probabilities(120*157*24*2),correlations(120*157*3*3*2){
        std::ifstream in(filename,std::ios::binary);
        char magic[8]; in.read(magic,8);
        if(!in||memcmp(magic,"RSCPv2\0\0",8))throw std::runtime_error("invalid table header");
        auto receive=[&](auto& a){in.read(reinterpret_cast<char*>(a.data()),a.size()*sizeof(a[0]));};
        receive(frame);receive(product);receive(inverse);receive(length);receive(permutation);
        receive(probabilities);receive(correlations);
        if(!in||in.peek()!=EOF)throw std::runtime_error("invalid table length");
    }
    Byte frame_for(const Byte *ports,int slot) const {
        std::array<Byte,3> m{ports[0],ports[1],ports[2]};
        std::sort(m.begin(),m.end());
        return frame[((m[0]*12+m[1])*12+m[2])*12+ports[slot]];
    }
    double prob(unsigned u,unsigned t,unsigned blade,unsigned arm) const{return probabilities[(((u*157+t)*24+blade)*2+arm)];}
    double corr(unsigned u,unsigned t,unsigned a,unsigned b,unsigned arm) const{return correlations[((((u*157+t)*3+a)*3+b)*2+arm)];}
};
struct Run {
    Id n; Key seed;
    const Neighbours* nbr; const Byte* reciprocal;const Byte* mouth;const Byte* core;
    const Key* keys;Byte* rows;
    const Table &table;
    std::vector<Key> ballot;
    std::vector<uint16_t> last;
    BoundaryClosure boundary;
    Key offers=0, strict=0,quiet=0,abstain=0;
    Id maxdepth=0;
    std::array<Key,9> probe_counts{};
    std::array<Key,157> trials{};
    std::array<Key,120> charts{};
    std::array<Key,24> blades{};
    explicit Run(Id owners,Key seed_,const Neighbours* graph,const Byte* reverse,const Byte* native_mouth,
                 const Byte* core_,const Key* keys_,Byte* out,const Table& tab)
        :n(owners),seed(seed_),nbr(graph),reciprocal(reverse),mouth(native_mouth),core(core_),keys(keys_),rows(out),table(tab),ballot(n),last(n,0),boundary(graph,owners){}
    Byte* row(Id a) const{return rows+Key(a)*width;}
    Key key(Id a) const{return keys?keys[a]:a;}
    bool reporting(Id a) const {return !core||core[a];}
    void initialize() {
        for(Id i=0;i<n;++i){
            if(keys&&i&&key(i-1)>=key(i))throw std::runtime_error("unordered/duplicate native key");
            Byte* r=row(i);std::fill(r,r+width,255);
            for(unsigned s=0;s<3;++s){
                if(mouth[3*Key(i)+s]>=12)throw std::runtime_error("invalid contracted port");
                for(unsigned j=0;j<s;++j)if(mouth[3*Key(i)+s]==mouth[3*Key(i)+j])throw std::runtime_error("duplicate physical mouth");
                Id b=nbr[i][s];if(b==missing)continue;
                unsigned j=reciprocal[3*Key(i)+s];
                if(b==i||b>=n||j>=3||nbr[b][j]!=i||reciprocal[3*Key(b)+j]!=s)throw std::runtime_error("nonreciprocal offer");
            }
            Key k=key(i);
            ballot[i]=mix(k+seed);
            unsigned basis=choice(seed,k,1,7);
            r[0]=r[1]=basis==0?0:basis==6?2:1;
            r[2]=r[1]==1?1:0;
            r[7]=0;
            for(unsigned s=0;s<3;++s)if(choice(seed,k,2+s,16))r[7]|=1u<<s;
            store64(r+14,ballot[i]);
            r[22]=0;r[47]=0;
        }
    }
    void process(Id a,unsigned s,Id b,unsigned t){
        Byte *x=row(a),*y=row(b);
        unsigned before=x[1],other=y[1],status=0;
        ++offers;boundary.gateway(a,b);
        std::array<Id,8> fp{a,b,nbr[a][0],nbr[a][1],nbr[a][2],nbr[b][0],nbr[b][1],nbr[b][2]};
        if(!(x[7]&(1<<s))||!(y[7]&(1<<t))){status=3;++abstain;store16(x+8+2*s,0);store16(y+8+2*t,0);}
        else{
            unsigned depth=1;
            for(Id p:fp)if(p!=missing)depth=std::max<unsigned>(depth,last[p]+1);
            for(Id p:fp)if(p!=missing)last[p]=depth;
            store16(x+8+2*s,depth);store16(y+8+2*t,depth);maxdepth=std::max(maxdepth,depth);
            if((before==2&&other==0)||(other==2&&before==0)){
                ++strict;status=1;x[1]=y[1]=1;x[2]=y[2]=2;x[3]=s;y[3]=t;
            }else ++quiet;
        }
        x[4+s]=before|(other<<2)|(status<<4);y[4+t]=other|(before<<2)|(status<<4);
    }
    void settle() {
        std::vector<Id> order(n),scratch(n);std::iota(order.begin(),order.end(),0);
        for(unsigned shift=0;shift<64;shift+=16){
            std::vector<Id> position(65536,0);
            for(Id i:order)++position[(ballot[i]>>shift)&65535];
            Id end=0;
            for(auto &bin:position){Id size=bin;bin=end;end+=size;}
            for(Id i:order)scratch[position[(ballot[i]>>shift)&65535]++]=i;
            scratch.swap(order);
        }
        // This lexicographic serialization is a legal linear extension of the sealed
        // Book. Native rank tuples compare high component then low component.
        for(auto it=order.rbegin();it!=order.rend();++it){
            Id a=*it;std::array<unsigned,3> slots{0,1,2};
            std::sort(slots.begin(),slots.end(),[&](unsigned i,unsigned j){
                Id u=nbr[a][i],v=nbr[a][j];
                return u!=missing&&(v==missing||ballot[u]>ballot[v]);
            });
            for(unsigned s:slots){
                Id b=nbr[a][s];if(b==missing||ballot[a]<=ballot[b])continue;
                process(a,s,b,reciprocal[3*Key(a)+s]);
            }
        }
    }
    static unsigned clock_ticks(unsigned t) {
        if(t==0)return 0;
        if(t<=24)return t%2?1:11;
        return 2;
    }
    int sibling_slot(Id a) const {
        Key k=key(a);
        Key target=(k&~Key(3))+(k%4==3?0:3);
        for(unsigned s=0;s<3;++s)if(nbr[a][s]!=missing && key(nbr[a][s])==target)return s;
        return -1;
    }
    bool terminal_grant(Id source,Id receiver) const {
        // All sibling routes occupy their parent's central child. A single
        // closed reservation wave compares mutually enrolled proposals before
        // touching any stock, so unsuccessful requests cause no extra traffic.
        Id center=key(source)%4==3?source:receiver;
        Id winner=missing;
        auto offer=[&](Id a){
            int slot=sibling_slot(a);
            if(slot<0)return;
            Id b=nbr[a][slot];unsigned back=reciprocal[3*Key(a)+slot];
            if((row(a)[7]&(1<<slot))&&(row(b)[7]&(1<<back))&&
               (winner==missing||ballot[a]>ballot[winner]))winner=a;
        };
        offer(center);
        for(Id child:nbr[center])if(child!=missing)offer(child);
        return source==winner;
    }
    void probe(Id a){
        Byte* r=row(a);Key k=key(a);int s=sibling_slot(a);
        bool clean=boundary.clean(a);
        if(s<0){r[22]=6;r[47]=0;if(reporting(a))throw std::runtime_error("reporting owner lacks native sibling gateway");return;}
        Id b=nbr[a][s];unsigned t=reciprocal[3*Key(a)+s];clean=clean&&boundary.clean(b);
        for(Id owner:{a,b})for(Id neighbour:nbr[owner])clean=clean&&neighbour!=missing&&boundary.clean(neighbour);
        Id partner=missing;
        if(r[2]==2){partner=nbr[a][r[3]];if(partner==missing)throw std::runtime_error("missing formed partner");clean=clean&&boundary.clean(partner);}
        if(reporting(a)&&!clean)throw std::runtime_error("core records influenced by omitted exterior");
        r[47]=clean;r[23]=s;
        if(!clean){r[22]=6;return;}
        if(r[2]==0){r[22]=2;return;}
        if(partner!=missing&&key(a)>key(partner)){r[22]=3;return;}
        if((r[7]&(1<<s))==0||(row(b)[7]&(1<<t))==0){r[22]=4;return;}
        if(!terminal_grant(a,b)){r[22]=7;return;}
        // A formed original stays reserved to its own partner. This also
        // prevents a winning neighbour family from displacing that reference.
        if(row(b)[2]==2&&b!=partner){r[22]=8;return;}
        auto ma=mouth+3*Key(a),mb=mouth+3*Key(b);
        Byte fa=table.frame_for(ma,s),fb=table.frame_for(mb,t);
        if(fa==255||fb==255){r[22]=5;return;}
        // On an internal child-tree edge the published signed rule uses the
        // minimum native pulse word in ascending orientation and its adjoint
        // in reverse. This is the inherited frame's actual local factor.
        unsigned chart=k<key(b)?2*table.product[60*table.inverse[fb]+fa]:2*table.product[60*table.inverse[fa]+fb]+1;
        if(table.permutation[12*chart+ma[s]]!=mb[t])throw std::runtime_error("chart does not transport physical mouth");
        r[22]=1;r[24]=chart;r[25]=ma[s];r[26]=mb[t];r[27]=ma[s];r[28]=table.permutation[12*chart+ma[s]];
        unsigned trial=choice(seed,k,32,157),blade=choice(seed,k,33,24);
        r[29]=trial;r[30]=blade;
        // Complete one-stock populations: raw-return and chart-corrected return
        // are two fresh full-source cohorts with the same primary ballots.
        unsigned ticks=clock_ticks(trial);
        unsigned outbound=12*table.length[chart]+ticks+12; // two full gateway swaps parked or running equally
        unsigned roundtrip=outbound+12*table.length[chart];
        store16(r+40,outbound);store16(r+42,roundtrip);
        // This matched held native spatial hand is parked during local staging.
        // CURRENT_EPOCH spatial_clock reads a port-zero click in two launch phases.
        unsigned hand=0;
        for(unsigned arm=0;arm<2;++arm){
            double angle=(5-std::sqrt(5.0))/2*(arm?roundtrip:outbound)*pi/6.;
            for(unsigned axis=0;axis<2;++axis){
                double p=1./6+(axis?std::sin(angle):std::cos(angle))/(4*std::sqrt(3.0));
                if(outcome(seed,k,34+2*arm+axis,p))hand|=1u<<(2*arm+axis);
            }
        }
        r[33]=hand;
        if(r[2]==1){
            // The two booked exchanges write Q(final)-Q(initial) to the route.
            // The held-reference effect overlaps |I> only on its zero-shift
            // sector. Blades 22/23 exchange weak levels of different charge.
            for(unsigned arm=0;arm<2;++arm){
                double plus=blade>=22 ? 0.5 : table.prob(chart,trial,blade,arm);
                r[31+arm]=outcome(seed,k,50+arm,plus);
            }
        }else{
            unsigned own=choice(seed,k,52,3),held=choice(seed,k,53,3);
            r[34]=own+4*held;
            for(unsigned arm=0;arm<2;++arm){
                unsigned self=choice(seed,k,54+2*arm,2);
                // At a strict birth the formation flux distinguishes the two
                // initial weak charges. A distinct route records their change
                // as well. On the formation seam itself the two shifts add to
                // Q(final)-Q(preparation), preserving coherences at fixed final
                // charge. This apparatus reads matter and traces out the links.
                double correlate=own==2 && (b==partner || held==2)
                        ? table.corr(chart,trial,own,held,arm) : 0.0;
                bool equal=outcome(seed,k,55+2*arm,(1+correlate)/2);
                r[35+arm]=self|((equal?self:1-self)<<1);
            }
        }
        // Independent matched local collar: (|double,vacant> +/- i|vacant,double>)/sqrt2.
        // Strict coarse write keeps the two d heads. Decode and project the
        // positive reunion; a deliberate fine sign copy yields 1/2.
        unsigned sign=choice(seed,k,58,2),copy=choice(seed,k,59,2);
        double accept=copy?0.5:(sign?0.:1.);
        r[44]=sign|(copy<<1)|(outcome(seed,k,60,accept)<<2);
        if(reporting(a)){++trials[trial];++charts[chart];++blades[blade];}
    }
    void acquire() {
        // No detector reads feed into another source's grant or pointer.
        // For a formed pair only the lower-address end turns the stock and
        // its actual partner remains an untouched reference until readout.
        for(Id a=0;a<n;++a){probe(a);if(reporting(a))++probe_counts[row(a)[22]];}
        for(Id a=0;a<n;++a){
            Byte* r=row(a);if(r[22]!=1)continue;
            Id b=nbr[a][r[23]];unsigned rev=reciprocal[3*Key(a)+r[23]];
            row(b)[37+rev]=(r[2]==1?8:16)|((r[2]==1?r[31]:r[35]&1)<<1)|(r[2]==1?r[32]:r[36]&1);
            if(r[2]==2){
                Byte* held=row(nbr[a][r[3]]);
                held[45]=r[34]/4;held[46]=((r[35]>>1)&1)|(((r[36]>>1)&1)<<1);
            }
        }
    }
    template<class T> static void list(std::ostream& out,const T &arr){
        out<<"[";bool first=true;for(auto e:arr){if(!first)out<<",";first=false;out<<+e;}out<<"]";
    }
    void summary(const std::string &path){
        std::ofstream out(path);
        if(!out)throw std::runtime_error("cannot open result summary");
        Key num_core=core?std::count_if(core,core+n,[](Byte b){return b!=0;}):n;
        out<<"{\n\"seed\":"<<seed<<",\"owners_including_halo\":"<<n<<",\"reported_owners\":"<<num_core<<",\"row_bytes\":"<<width<<",\"max_dependency_depth\":"<<maxdepth
           <<",\"processed_gateway_opportunities_all_owners\":"<<offers<<",\"strict_all_owners\":"<<strict<<",\"quiet_all_owners\":"<<quiet<<",\"abstained_all_owners\":"<<abstain<<",\"core_probe_status_counts\":";
        list(out,probe_counts);out<<",\"core_trial_counts\":";list(out,trials);out<<",\"core_signed_chart_counts\":";list(out,charts);out<<",\"core_analyzer_counts\":";list(out,blades);
        out<<",\"terminal_reader\":\"matter-only, unread electric links; chart compensation at receiver before return exchange\""
           <<",\"all_core_dependencies_certified\":true}\n";
        if(!out)throw std::runtime_error("cannot write result summary");
    }
};
int main(int argc,char** argv)try{
    std::map<std::string,std::string> args;
    if((argc-1)%2)throw std::runtime_error("use --argument value");
    for(int i=1;i<argc;i+=2)if(!args.emplace(argv[i],argv[i+1]).second)throw std::runtime_error("duplicate argument");
    Key n=std::stoull(args.at("--owners"));
    if(!n||n>=missing)throw std::runtime_error("oversize owner index");
    auto data=args.at("--geometry")+"/";
    Table tab(args.at("--tables"));
    auto peer=(const Neighbours*)mapped(data+"neighbors.u32",12*n);
    auto rev=(const Byte*)mapped(data+"reverse.u8",3*n);
    auto ports=(const Byte*)mapped(data+"ports.u8",3*n);
    auto core=args.at("--core")=="all"?nullptr:(const Byte*)mapped(args.at("--core"),n);
    auto keys=args.at("--keys")=="implicit"?nullptr:(const Key*)mapped(args.at("--keys"),8*n);
    auto out=(Byte*)mapped(args.at("--rows"),width*n,true);
    Run run(n,std::stoull(args.at("--seed")),peer,rev,ports,core,keys,out,tab);
    run.initialize();run.settle();run.acquire();run.summary(args.at("--summary"));
    if(msync(out,width*n,MS_SYNC))throw std::runtime_error("output flush");
    return 0;
}catch(const std::exception& e){std::cerr<<"coupled_run: "<<e.what()<<"\n";return 1;}
