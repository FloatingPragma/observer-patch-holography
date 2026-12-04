// Count joint receipts on paths selected only from the public booking record.
#include <charconv>
#include <limits>
#include <string_view>
#define main reciprocal_batch_main
#include "coupled_run.cpp"
#undef main

using Local = std::array<unsigned,3>;
struct Path {
    std::vector<Id> owners;
    std::vector<unsigned> forward, backward;
};

void extend(const Neighbours* graph, const Byte* reverse, Path& path,
            std::vector<Path>& paths) {
    if (path.owners.size() >= 4 && path.owners.front() < path.owners.back())
        paths.push_back(path);
    if (path.owners.size() == 5) return;
    Id here = path.owners.back();
    for (unsigned s=0; s<3; ++s) {
        Id next = graph[here][s];
        if (std::find(path.owners.begin(), path.owners.end(), next) != path.owners.end()) continue;
        path.owners.push_back(next);
        path.forward.push_back(s);
        path.backward.push_back(reverse[3*here+s]);
        extend(graph, reverse, path, paths);
        path.backward.pop_back();
        path.forward.pop_back();
        path.owners.pop_back();
    }
}

using Counts = std::array<Key,7>; // neither, first only, last only, then 00,01,10,11
using Panel = std::array<Counts,3>; // shared guard, independent, direct guard

void read_path(const Path& path, const std::vector<Local>& depth,
               const std::vector<Local>& earlier, const Run& run, Panel& counts) {
    const auto& p = path.owners;
    unsigned n = unsigned(p.size())-1;
    std::array<unsigned,4> d{};
    for (unsigned i=0; i<n; ++i) {
        d[i]=depth[p[i]][path.forward[i]];
        if (!d[i]) return;
    }
    unsigned arm = n==4 ? 0 : 2;
    if (n==4 && !earlier[p[0]][path.forward[0]] && !earlier[p[1]][path.backward[0]]
             && !earlier[p[3]][path.forward[3]] && !earlier[p[4]][path.backward[3]]) {
        arm=1;
    } else {
        if (d[1] >= d[0] || d[n-2] >= d[n-1]) return;
        // The last required slot at an interior vertex has exactly one
        // earlier booked slot, the other path edge. End vertices have none.
        for (unsigned i=0; i<=n; ++i) {
            unsigned last;
            if (i==0) last=path.forward[0];
            else if (i==n || d[i-1]>d[i]) last=path.backward[i-1];
            else last=path.forward[i];
            unsigned expected=(i>0 && i<n) ? 1 : 0;
            if (earlier[p[i]][last] != expected) return;
        }
    }
    Byte first=run.row(p[1])[4+path.backward[0]];
    Byte last=run.row(p[n-1])[4+path.forward[n-1]];
    auto check=[&](Byte own, Byte peer) {
        if ((own>>4)!=(peer>>4) || (own&3)!=((peer>>2)&3) || ((own>>2)&3)!=(peer&3))
            throw std::runtime_error("Mismatched reciprocal birth or load");
    };
    check(first,run.row(p[0])[4+path.forward[0]]);
    check(last,run.row(p[n])[4+path.backward[n-1]]);
    bool a=(first>>4)==1, b=(last>>4)==1;
    unsigned bin;
    if (a && b) bin=3+2*((first&3)==2)+((last&3)==2);
    else bin=a ? 1 : b ? 2 : 0;
    ++counts[arm][bin];
}

Key seed_number(std::string_view digits) {
    Key value;
    auto [end, error] = std::from_chars(digits.data(), digits.data() + digits.size(), value);
    if (error != std::errc{} || end != digits.data() + digits.size())
        throw std::invalid_argument("Expected an unsigned decimal seed or count");
    return value;
}

int main(int argc, char** argv) try {
    if (argc!=4) throw std::runtime_error("Expected geometry directory, first seed and number of seeds");
    const Key first=seed_number(argv[2]), trials=seed_number(argv[3]);
    if (!trials || trials%4 || trials-1 > std::numeric_limits<Key>::max()-first)
        throw std::invalid_argument("Expected four equal blocks within the seed range");
    std::string folder=std::string(argv[1])+"/";
    constexpr Id n=80;
    auto graph=static_cast<const Neighbours*>(mapped(folder+"neighbors.u32",12*n));
    auto reverse=static_cast<const Byte*>(mapped(folder+"reverse.u8",3*n));
    auto mouths=static_cast<const Byte*>(mapped(folder+"ports.u8",3*n));
    Table table(folder+"tables.bin");
    std::vector<Path> paths;
    for (Id i=0; i<n; ++i) {
        Path path{{i},{},{}};
        extend(graph,reverse,path,paths);
    }
    std::vector<Byte> rows(n*width);
    std::vector<Local> depth(n), earlier(n);
    std::array<Panel,4> blocks{};
    for (Key k=0; k<trials; ++k) {
        Run run(n, first+k, graph, reverse, mouths, nullptr, nullptr, rows.data(), table);
        run.initialize();
        run.settle();
        for (Id a=0; a<n; ++a) {
            for (unsigned s=0; s<3; ++s) {
                const Byte* slot=run.row(a)+8+2*s;
                depth[a][s]=slot[0]+256u*slot[1];
            }
            for (unsigned s=0; s<3; ++s)
                earlier[a][s]=std::count_if(depth[a].begin(),depth[a].end(),
                    [&](unsigned d) { return d && d<depth[a][s]; });
        }
        for (const auto& path:paths) read_path(path,depth,earlier,run,blocks[k/(trials/4)]);
    }
    for (const auto& block:blocks) for (const auto& arm:block) {
        for (auto v:arm) std::cout << v << ' ';
        std::cout << '\n';
    }
    return 0;
} catch (const std::exception& e) {std::cerr << e.what() << '\n';return 1;}
