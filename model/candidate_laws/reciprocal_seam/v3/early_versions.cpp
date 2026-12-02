// Execute the first two productive-or-sealing v3 comparisons on every home.
// Each version reads only snapshots already completed by the prior pass.
#define main native_coupled_main
#include "../coupled/coupled_run.cpp"
#undef main

namespace {
struct Fact {
    Id origin;
    Byte value;
    Byte supplier_slot;
    Byte offered_by;
};
using Fresh = std::array<Fact, 6>;

struct Totals {
    Key attempted=0, productive=0, seals=0, facts=0, multi_port=0, exclusive_multi_port=0;
    std::array<Key,7> sizes{};
    std::array<Key,3> values{};
    void accept(const Fresh& fresh, unsigned count) {
        ++attempted;
        ++sizes[count];
        if (!count) { ++seals; return; }
        ++productive;
        facts+=count;
        unsigned suppliers=0, exclusive=0;
        for (unsigned i=0; i<count; ++i) {
            const auto& f=fresh[i];
            unsigned chosen=1u<<f.supplier_slot;
            suppliers |= chosen;
            if (f.offered_by==chosen) exclusive |= chosen;
            ++values[f.value];
        }
        if (suppliers & (suppliers-1)) ++multi_port;
        if (exclusive & (exclusive-1)) ++exclusive_multi_port;
    }
};

template<size_t N> void print_array(const std::array<Key,N>& a) {
    std::cout<<"[";
    for (size_t i=0; i<N; ++i) std::cout<<(i?",":"")<<a[i];
    std::cout<<"]";
}

void print_totals(const Totals& t) {
    std::cout<<"{\"attempted\":"<<t.attempted<<",\"productive_updates\":"<<t.productive
             <<",\"new_seals\":"<<t.seals<<",\"new_origin_readings\":"<<t.facts
             <<",\"multiple_supplying_ports\":"<<t.multi_port
             <<",\"exclusive_new_origins_at_multiple_ports\":"<<t.exclusive_multi_port
             <<",\"counts_by_number_of_arrivals_0_through_6\":";
    print_array(t.sizes);
    std::cout<<",\"counts_by_measured_load\":";
    print_array(t.values);
    std::cout<<"}";
}

void emit_owner(std::ostream& out, Id owner, unsigned version, const Fresh& fresh, unsigned size) {
    out<<owner<<" "<<version<<" "<<size;
    for (unsigned k=0; k<size; ++k)
        out<<" "<<fresh[k].origin<<" "<<unsigned(fresh[k].value)<<" "<<unsigned(fresh[k].supplier_slot);
    out<<"\n";
}
}

int main(int argc, char** argv) try {
    if (argc!=5) throw std::runtime_error("usage: early_versions FOLDER OWNERS OWNER_TO_EXPORT|all RECORDS");
    std::string base=argv[1], selected=argv[3];
    const auto owner_count=std::stoull(argv[2]);
    if (!owner_count || owner_count>=missing) throw std::runtime_error("Invalid owner count");
    const Id n=Id(owner_count), target=selected=="all" ? missing:Id(std::stoul(selected));
    if (selected!="all" && target>=n) throw std::runtime_error("Invalid selected owner");
    auto graph=static_cast<const Neighbours*>(mapped(base+"/neighbors.u32",Key(n)*sizeof(Neighbours)));
    auto back=static_cast<const Byte*>(mapped(base+"/reverse.u8",Key(n)*3));
    auto rows=static_cast<const Byte*>(mapped(base+"/rows.u8",Key(n)*width));
    std::vector<Byte> loads(n), enrolled(n);
    // Every source payload comes from both ends of its earliest enrolled seam;
    // an isolated owner keeps the original single-owner preparation.
    for (Id i=0; i<n; ++i) {
        const Byte *r=rows+Key(i)*width;
        if (r[47]!=1) throw std::runtime_error("Uncertified native source");
        loads[i]=r[0];
        unsigned first=65535;
        for (unsigned s=0; s<3; ++s) {
            Id j=graph[i][s];
            Byte t=back[3*Key(i)+s];
            if (j>=n || i==j || t>2 || graph[j][t]!=i || back[3*Key(j)+t]!=s)
                throw std::runtime_error("Invalid native reciprocal slot");
            const Byte *p=rows+Key(j)*width;
            unsigned depth=r[8+2*s]+256*r[9+2*s], peer_depth=p[8+2*t]+256*p[9+2*t];
            bool grants=(r[7]&(1u<<s)) && (p[7]&(1u<<t));
            unsigned x=r[4+s], y=p[4+t];
            if (grants!=(depth>0) || depth!=peer_depth || (x>>4)!=(y>>4)
                    || (grants ? (x>>4)>1 : (x>>4)!=3))
                throw std::runtime_error("Native endpoint enrollment or decision mismatch");
            if (!grants) continue;
            if ((x&3)!=((y>>2)&3) || (y&3)!=((x>>2)&3) || (x&3)>2)
                throw std::runtime_error("Source/peer readings differ");
            enrolled[i] |= Byte(1u<<s);
            if (depth<first) { first=depth; loads[i]=Byte(x&3); }
        }
        if (loads[i]!=r[0] || loads[i]>2) throw std::runtime_error("Source reading disagrees with seal");
    }
    munmap(const_cast<Byte*>(rows), Key(n)*width);
    munmap(const_cast<Byte*>(back), Key(n)*3);
    std::ofstream export_stream(argv[4]);
    if (!export_stream) throw std::runtime_error("Could not open record export");
    std::vector<std::array<Byte,3>> first_incoming(n);
    Totals first, second;
    for (Id i=0; i<n; ++i) {
        Fresh fresh;
        unsigned size=0;
        for (Byte s=0; s<3; ++s) if (enrolled[i]&(1u<<s)) {
            Id peer=graph[i][s];
            first_incoming[i][s]=loads[peer];
            fresh[size++]={peer, first_incoming[i][s], s, Byte(1u<<s)};
        }
        first.accept(fresh,size);
        if (target==missing || target==i) emit_owner(export_stream,i,1,fresh,size);
    }
    for (Id i=0; i<n; ++i) {
        if (!enrolled[i]) continue;  // This home already sealed on its empty first comparison.
        Fresh fresh;
        unsigned size=0;
        for (Byte s=0; s<3; ++s) if (enrolled[i]&(1u<<s)) {
            Id peer=graph[i][s];  // Its local and direct-origin catalogue is now immutable.
            for (Byte q=0; q<3; ++q) if (enrolled[peer]&(1u<<q)) {
                Id origin=graph[peer][q];
                if (origin==i) continue;
                bool known=false;
                for (Byte own=0; own<3; ++own)
                    if ((enrolled[i]&(1u<<own)) && graph[i][own]==origin) known=true;
                if (known) continue;
                auto it=std::find_if(fresh.begin(), fresh.begin()+size,
                                     [origin](const Fact& f){ return f.origin==origin; });
                Byte incoming=first_incoming[peer][q];
                if (it==fresh.begin()+size) {
                    if (size==fresh.size()) throw std::runtime_error("Excess two-hop arrivals");
                    fresh[size++]={origin,incoming,s,Byte(1u<<s)};
                } else {
                    if (it->value!=incoming) throw std::runtime_error("Different readings for a duplicate tag");
                    it->offered_by|=Byte(1u<<s);
                }
            }
        }
        second.accept(fresh,size);
        if (target==missing || target==i) emit_owner(export_stream,i,2,fresh,size);
    }
    export_stream.close();
    if (!export_stream) throw std::runtime_error("Incomplete bounded export");
    std::cout<<"{\"owners\":"<<n<<",\"version_one\":"; print_totals(first);
    std::cout<<",\"version_two\":"; print_totals(second); std::cout<<"}\n";
    return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<"\n"; return 1; }
