// Exhaustive load-conserving interventions in fully interior components of
// mutually enrolled extreme homes on the buffered Level 202 preparation.
#define main registered_kernel_main
#include "../../coupled/coupled_run.cpp"
#undef main

struct Offer {
    Id left, right;
    unsigned slot;
    Key high, low;
};

struct Summary {
    Key components = 0, excluded_core_halo_components = 0, tested = 0;
    Key excluded_opposite_seams = 0, verified = 0, max_component = 0;
    std::map<int, Key> load_reach, decision_reach;
    int furthest = -1;
    Id source_a = 0, source_b = 0, receiver = 0;
    unsigned initial_a = 0, initial_b = 0, baseline = 0, reversed = 0;
    std::vector<std::array<Id, 3>> changed;
    std::vector<std::array<Id, 3>> changed_homes;
};

int main(int argc, char** argv) try {
    if (argc != 3) throw std::runtime_error("usage: level202_seam_flip GEOMETRY_DIR OWNERS");
    std::string dir = std::string(argv[1]) + "/";
    Id n = std::stoul(argv[2]);
    auto graph = static_cast<const Neighbours*>(mapped(dir+"neighbors.u32", Key(n)*sizeof(Neighbours)));
    auto back = static_cast<const Byte*>(mapped(dir+"reverse.u8", Key(n)*3));
    auto core = static_cast<const Byte*>(mapped(dir+"core-mask.u8", n));
    auto rows = static_cast<const Byte*>(mapped(dir+"rows.u8", Key(n)*width));
    auto row = [&](Id i){ return rows+Key(i)*width; };
    auto ballot_at = [&](Id i){ Key k; memcpy(&k,row(i)+14,sizeof(k)); return k; };
    auto enrolled = [&](Id a,unsigned s,Id b){
        return (row(a)[7] & (1u<<s)) && (row(b)[7] & (1u<<back[3*Key(a)+s]));
    };
    std::vector<Byte> seen(n);
    std::vector<Id> local(n);
    std::vector<int> distance(n, -1);
    Summary totals;
    std::vector<Id> comp, frontier;
    std::vector<Offer> offers;
    for (Id root=0; root<n; ++root) {
        if (seen[root] || row(root)[0]==1) continue;
        comp.clear(); offers.clear(); comp.push_back(root); local[root]=0; seen[root]=1;
        bool interior = true;
        for (size_t p=0; p<comp.size(); ++p) {
            Id a=comp[p]; interior = interior && core[a];
            for (unsigned s=0; s<3; ++s) {
                Id b=graph[a][s];
                if (b==missing) { interior=false; continue; }
                if (row(b)[0]==1 || !enrolled(a,s,b)) continue;
                if (!seen[b]) { seen[b]=1; local[b]=comp.size(); comp.push_back(b); }
                if (a<b) {
                    Key u=ballot_at(a), v=ballot_at(b);
                    offers.push_back({local[a],local[b],s,std::max(u,v),std::min(u,v)});
                }
            }
        }
        if (offers.empty()) continue;
        if (!interior) {
            ++totals.excluded_core_halo_components;
            for (const auto& e: offers)
                totals.excluded_opposite_seams += row(comp[e.left])[0]!=row(comp[e.right])[0];
            continue;
        }
        ++totals.components;
        totals.max_component = std::max<Key>(totals.max_component,comp.size());
        std::sort(offers.begin(),offers.end(),[](const Offer& x,const Offer& y){
            return std::tie(x.high,x.low)>std::tie(y.high,y.low);
        });
        std::vector<Byte> homes(comp.size()), expected(offers.size());
        for (size_t i=0; i<comp.size(); ++i) homes[i]=row(comp[i])[0];
        auto settle = [&](std::vector<Byte>& current,std::vector<Byte>& decisions) {
            for (size_t k=0; k<offers.size(); ++k) {
                auto e=offers[k];
                bool strict = std::abs(int(current[e.left])-int(current[e.right]))==2;
                decisions[k]=strict;
                if (strict) current[e.left]=current[e.right]=1;
            }
        };
        auto final_load=homes;
        settle(final_load,expected);
        for (size_t i=0; i<comp.size(); ++i)
            if (final_load[i]!=row(comp[i])[1]) throw std::runtime_error("Baseline final load differs");
        for (size_t k=0; k<offers.size(); ++k) {
            const auto& e=offers[k];
            if (expected[k]!=(row(comp[e.left])[4+e.slot]>>4))
                throw std::runtime_error("Baseline decision differs");
            ++totals.verified;
        }
        for (const auto& source: offers) {
            if (homes[source.left]==homes[source.right]) continue;
            ++totals.tested;
            auto altered=homes, decisions=expected;
            std::swap(altered[source.left],altered[source.right]);
            settle(altered,decisions);
            // True shortest gateway distances, including routes through singles.
            // comp.size()-1 bounds the distance to any changed material or write.
            Id a=comp[source.left], b=comp[source.right];
            frontier={a,b}; distance[a]=distance[b]=0;
            Id pending=comp.size()-2;
            for (size_t f=0; pending && f<frontier.size(); ++f) {
                Id v=frontier[f];
                for (Id u: graph[v]) {
                    if (u==missing) throw std::runtime_error("Receiver distance touches missing exterior");
                    if (distance[u]>=0) continue;
                    distance[u]=distance[v]+1; frontier.push_back(u);
                    if (local[u]<comp.size() && comp[local[u]]==u) --pending;
                }
            }
            if (pending) throw std::runtime_error("Incomplete distance census");
            int load_max=-1, decision_max=-1;
            Id witness=0;
            for (size_t i=0; i<comp.size(); ++i) if (altered[i]!=final_load[i]) {
                if (distance[comp[i]]>load_max) { load_max=distance[comp[i]]; witness=i; }
            }
            for (size_t k=0; k<offers.size(); ++k) if (expected[k]!=decisions[k]) {
                const auto& e=offers[k];
                decision_max=std::max({decision_max,distance[comp[e.left]],distance[comp[e.right]]});
            }
            ++totals.load_reach[load_max]; ++totals.decision_reach[decision_max];
            if (load_max>totals.furthest) {
                totals.furthest=load_max; totals.source_a=a; totals.source_b=b;
                totals.initial_a=homes[source.left]; totals.initial_b=homes[source.right];
                totals.receiver=comp[witness]; totals.baseline=final_load[witness]; totals.reversed=altered[witness];
                totals.changed.clear();
                totals.changed_homes.clear();
                for (size_t i=0; i<comp.size(); ++i)
                    if (final_load[i]!=altered[i])
                        totals.changed_homes.push_back({comp[i],final_load[i],altered[i]});
                for (size_t k=0; k<offers.size(); ++k)
                    if (expected[k]!=decisions[k])
                        totals.changed.push_back({comp[offers[k].left],comp[offers[k].right],expected[k]});
            }
            for (Id u: frontier) distance[u]=-1;
        }
    }
    auto histogram = [](const std::map<int,Key>& counts) {
        std::cout<<"{"; bool first=true;
        for (auto [distance,count]: counts) {
            if (!first) std::cout<<",";
            std::cout<<"\""<<distance<<"\":"<<count; first=false;
        }
        std::cout<<"}";
    };
    std::cout<<"{\"tested_seams\":"<<totals.tested<<",\"verified_original_decisions\":"<<totals.verified
             <<",\"interior_components_with_offers\":"<<totals.components
             <<",\"excluded_halo_contact_components\":"<<totals.excluded_core_halo_components
             <<",\"excluded_opposite_seams_in_those_components\":"<<totals.excluded_opposite_seams
             <<",\"largest_interior_extreme_component\":"<<totals.max_component
             <<",\"maximum_distance_to_changed_home_histogram\":";histogram(totals.load_reach);
    std::cout<<",\"maximum_distance_to_changed_shared_decision_histogram\":";histogram(totals.decision_reach);
    std::cout<<",\"furthest_changed_home_example\":{\"source_buffer_indices\":["<<totals.source_a<<","<<totals.source_b
             <<"],\"initial_loads\":["<<totals.initial_a<<","<<totals.initial_b
             <<"],\"receiver_buffer_index\":"<<totals.receiver<<",\"gateway_distance\":"<<totals.furthest
             <<",\"settled_loads_original_reversed\":["<<totals.baseline<<","<<totals.reversed
             <<"],\"changed_seams_in_service_order_with_original_strict_bit\":[";
    for (size_t i=0; i<totals.changed.size(); ++i) {
        auto e=totals.changed[i];
        std::cout<<(i?",":"")<<"["<<e[0]<<","<<e[1]<<","<<e[2]<<"]";
    }
    std::cout<<"],\"changed_homes_with_original_and_reversed_settled_load\":[";
    for (size_t i=0; i<totals.changed_homes.size(); ++i) {
        auto h=totals.changed_homes[i];
        std::cout<<(i?",":"")<<"["<<h[0]<<","<<h[1]<<","<<h[2]<<"]";
    }
    std::cout<<"]}}\n";
    return 0;
} catch (const std::exception& e) { std::cerr<<e.what()<<"\n"; return 1; }
