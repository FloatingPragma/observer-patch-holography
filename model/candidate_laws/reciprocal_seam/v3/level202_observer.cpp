// Stream the exact v3 journal prefix for one reporting observer. The cutoff
// is the first reachable halo owner. No unknown exterior path can be shorter.
#define main registered_primary_main
#include "../coupled/coupled_run.cpp"
#undef main

namespace {
struct Enrollment {
    std::vector<Neighbours> links;
    std::vector<Byte> loads;
    const Byte* core;
    bool reporting(Id i) const { return !core || core[i]!=0; }
};

Enrollment read_enrollment(const std::string& dir, Id n, bool whole_sphere) {
    auto graph = static_cast<const Neighbours*>(mapped(dir+"/neighbors.u32", Key(n)*sizeof(Neighbours)));
    auto reverse = static_cast<const Byte*>(mapped(dir+"/reverse.u8", Key(n)*3));
    auto rows = static_cast<const Byte*>(mapped(dir+"/rows.u8", Key(n)*width));
    auto core = whole_sphere ? nullptr : static_cast<const Byte*>(mapped(dir+"/core-mask.u8", n));
    Enrollment data{std::vector<Neighbours>(n, {missing,missing,missing}), std::vector<Byte>(n), core};
    for (Id i=0; i<n; ++i) {
        if (!data.reporting(i)) continue;
        const Byte* home=rows+Key(i)*width;
        if (home[47]!=1) throw std::runtime_error("Uncertified core primary input");
        unsigned first=65535;
        data.loads[i]=home[0];
        for (unsigned s=0; s<3; ++s) {
            Id j=graph[i][s];
            unsigned t=reverse[3*Key(i)+s];
            if (j>=n || t>=3 || graph[j][t]!=i || reverse[3*Key(j)+t]!=s)
                throw std::runtime_error("Incomplete or nonreciprocal core gateway");
            const Byte* peer=rows+Key(j)*width;
            unsigned x=home[4+s], y=peer[4+t];
            unsigned dep=home[8+2*s]+256*home[9+2*s], peer_dep=peer[8+2*t]+256*peer[9+2*t];
            bool mutual=(home[7] & (1<<s)) && (peer[7] & (1<<t));
            if (dep!=peer_dep || mutual!=(dep>0) || (x>>4)!=(y>>4) || (x>>4==3)!=!mutual)
                throw std::runtime_error("Primary grant mismatch");
            if (!mutual) continue;
            if ((x&3)!=((y>>2)&3) || (y&3)!=((x>>2)&3))
                throw std::runtime_error("Primary measurement mismatch");
            if (dep<first) { first=dep; data.loads[i]=Byte(x&3); }
            data.links[i][s]=j;
        }
        if (data.loads[i]>2 || data.loads[i]!=home[0]) throw std::runtime_error("First measured load mismatch");
    }
    return data;
}

std::vector<Id> distances(const Enrollment& data, Id start, Id& first_halo) {
    std::vector<Id> d(data.links.size(),missing);
    std::vector<Id> queue{start};
    d[start]=0;
    first_halo=missing;
    for (size_t k=0; k<queue.size(); ++k) {
        Id i=queue[k];
        for (Id j:data.links[i]) {
            if (j==missing) continue;
            if (!data.reporting(j)) { first_halo=std::min(first_halo,d[i]+1); continue; }
            if (d[j]!=missing) continue;
            d[j]=d[i]+1;
            queue.push_back(j);
        }
    }
    return d;
}

// Project the v3 update onto one tagged origin. An earlier shareholder sends
// its actual retained load. A receiver accepts the lowest-slot message in its
// first nonempty version. Other origins have no influence on this tag.
Key forward_one_origin(const Enrollment& data, Id origin, Id observer,
                       const std::vector<std::pair<Id,Byte>>& route, bool reverse_dispatch) {
    std::vector<Id> arrival(data.links.size(), missing);
    std::vector<Byte> port(data.links.size(), 255), value(data.links.size(), 255);
    std::vector<Id> senders{origin}, next;
    arrival[origin]=0;
    value[origin]=data.loads[origin];
    Key received=1;
    for (Id version=1; version<=route.size(); ++version) {
        next.clear();
        if (reverse_dispatch) std::reverse(senders.begin(), senders.end());
        for (Id sender:senders) {
            for (Id dest:data.links[sender]) {
                if (dest==missing || !data.reporting(dest) || arrival[dest]<version) continue;
                const auto& gateways=data.links[dest];
                auto match=std::find(gateways.begin(), gateways.end(), sender);
                if (match==gateways.end()) throw std::runtime_error("Missing reciprocal relay");
                Byte incoming=static_cast<Byte>(match-gateways.begin());
                if (arrival[dest]==missing) {
                    arrival[dest]=version;
                    value[dest]=value[sender];
                    port[dest]=incoming;
                    next.push_back(dest);
                } else {
                    if (value[dest]!=value[sender]) throw std::runtime_error("Copies of an origin disagree");
                    port[dest]=std::min(port[dest], incoming);
                }
            }
        }
        received+=next.size();
        next.swap(senders);
    }
    if (arrival[observer]!=route.size() || value[observer]!=data.loads[origin])
        throw std::runtime_error("Distant receiver failed direct signal replay");
    for (size_t k=0; k<route.size(); ++k) {
        auto [home,slot]=route[k];
        if (port[home]!=slot || arrival[home]!=route.size()-k || value[home]!=data.loads[origin])
            throw std::runtime_error("Distant receiver provenance differs in direct signal replay");
    }
    return received;
}

// Theorem 14 and the distance identity certify each eventual catalogue on a
// closed sphere. Count those catalogues in linear storage; the selected
// observer's individual arrival versions are computed separately.
void write_components(const Enrollment& data, const std::vector<Id>& selected_distances) {
    const Id n=data.links.size();
    std::vector<Byte> seen(n);
    std::vector<Id> queue;
    std::map<Id,Key> histogram;
    Id selected_size=0;
    Key enrolled_ends=0;
    for (Id i=0; i<n; ++i) {
        if (selected_distances[i]!=missing) { seen[i]=1; ++selected_size; }
        for (Id peer:data.links[i]) if (peer!=missing) ++enrolled_ends;
    }
    ++histogram[selected_size];
    for (Id i=0; i<n; ++i) {
        if (seen[i]) continue;
        seen[i]=1;
        queue.clear();
        queue.push_back(i);
        for (size_t k=0; k<queue.size(); ++k)
            for (Id peer:data.links[queue[k]])
                if (peer!=missing && !seen[peer]) { seen[peer]=1; queue.push_back(peer); }
        ++histogram[queue.size()];
    }
    Key memberships=0, owners=0, components=0;
    for (auto [size,count]:histogram) {
        memberships+=Key(size)*size*count;
        owners+=size*count;
        components+=count;
    }
    if (owners!=n || enrolled_ends%2) throw std::runtime_error("Incomplete component partition");
    std::cout<<",\"complete_graph_census\":{\"owners\":"<<owners
             <<",\"enrolled_seams\":"<<enrolled_ends/2<<",\"components\":"<<components
             <<",\"implied_origin_memberships\":"<<memberships
             <<",\"size_multiplicities\":[";
    bool first=true;
    for (auto [size,count]:histogram) {
        std::cout<<(first ? "" : ",")<<"["<<size<<","<<count<<"]";
        first=false;
    }
    std::cout<<"]}";
}
}

int main(int argc, char** argv) try {
    bool complete=(argc==6 && std::string(argv[5])=="--complete");
    if (argc!=5 && !complete) throw std::runtime_error("usage: level202_observer DIR OWNERS OBSERVER OUTPUT_DIR [--complete]");
    std::string dir=argv[1], out=argv[4];
    Id n=std::stoul(argv[2]), source=std::stoul(argv[3]);
    auto data=read_enrollment(dir,n,complete);
    if (source>=n || !data.reporting(source)) throw std::runtime_error("Observer outside reporting core");
    Id first_halo, ignored;
    auto d=distances(data,source,first_halo);
    std::vector<Byte> port(n,255);
    port[source]=3;
    for (Byte s=0; s<3; ++s) {
        Id peer=data.links[source][s];
        if (peer==missing || !data.reporting(peer)) continue;
        auto from_peer=distances(data,peer,ignored);
        for (Id i=0; i<n; ++i)
            if (d[i]<first_halo && d[i]>0 && port[i]==255 && from_peer[i]==d[i]-1) port[i]=s;
    }
    auto keys=complete ? nullptr : static_cast<const Key*>(mapped(dir+"/keys.u64",Key(n)*sizeof(Key)));
    auto key_of=[&](Id i)->Key { return keys ? keys[i] : i; };
    std::ofstream journal(out+"/origins.bin",std::ios::binary);
    Id deepest=source;
    Key count=0;
    for (Id i=0; i<n; ++i) {
        if (d[i]==missing || d[i]>=first_halo) continue;
        if (port[i]>3) throw std::runtime_error("Could not identify the previous version supplier");
        if (d[i]>d[deepest]) deepest=i;
        Key key=key_of(i);
        journal.write(reinterpret_cast<const char*>(&key), sizeof(Key));
        journal.write(reinterpret_cast<const char*>(&d[i]), sizeof(Id));
        journal.put(static_cast<char>(data.loads[i]));
        journal.put(static_cast<char>(port[i]));
        ++count;
    }
    journal.close();
    if (!journal) throw std::runtime_error("Incomplete origin journal");
    // Independently trace the lowest-slot supplier at *each* hop for one of
    // the most distant measured origins. Every handoff carries the same load.
    auto from_origin=distances(data,deepest,ignored);
    Id current=source;
    std::ofstream route(out+"/route.txt");
    std::vector<std::pair<Id,Byte>> handoffs;
    while (current!=deepest) {
        Id before=from_origin[current];
        Byte s=0;
        for (;s<3;++s) {
            Id p=data.links[current][s];
            if (p!=missing && data.reporting(p) && from_origin[p]==before-1) break;
        }
        if (s==3 || (current==source && s!=port[deepest])) throw std::runtime_error("Broken provenance route");
        Id next=data.links[current][s];
        handoffs.emplace_back(current,s);
        route<<key_of(current)<<" "<<before<<" "<<unsigned(s)<<" "<<key_of(next)<<"\n";
        current=next;
    }
    route.close();
    if (!route || from_origin[source]!=d[deepest]) throw std::runtime_error("Incomplete provenance route");
    auto forwards=forward_one_origin(data,deepest,source,handoffs,false);
    if (forward_one_origin(data,deepest,source,handoffs,true)!=forwards)
        throw std::runtime_error("Distinct signal dispatches disagree");
    std::cout<<"{\"origin_count\":"<<count<<",\"last_exact_version\":"<<d[deepest]
             <<",\"first_halo_version\":"<<(first_halo==missing ? "null":std::to_string(first_halo))
             <<",\"deepest_origin_key_offset\":"<<key_of(deepest)<<",\"deepest_origin_load\":"<<unsigned(data.loads[deepest])
             <<",\"direct_signal_replay\":{\"dispatch_orders\":2,\"matched_handoffs_in_each_order\":"<<handoffs.size()
             <<",\"received_sharp_load\":"<<unsigned(data.loads[deepest])<<",\"visited_core_owners_in_each_order\":"<<forwards<<"}"
             <<",\"supplier_offsets_by_native_slot\":[";
    for (unsigned s=0; s<3; ++s) {
        Id j=data.links[source][s];
        std::cout<<(s?",":"")<<(j==missing ? "null":std::to_string(key_of(j)));
    }
    std::cout<<"]";
    if (complete) write_components(data,d);
    std::cout<<"}\n";
    return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<"\n"; return 1; }
