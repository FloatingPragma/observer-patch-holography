// Replay a certified part of the Level 13 sphere, retaining its original owner keys.
#define main registered_coupled_main
#include "coupled_run.cpp"
#undef main

int main(int argc, char **argv) try {
    if (argc != 5) throw std::runtime_error("Expected geometry, table, owner count and seed");
    std::string path = std::string(argv[1]) + "/";
    Id n = std::stoul(argv[3]);
    Key seed = std::stoull(argv[4]);
    auto keys = static_cast<const Key *>(mapped(path+"keys", sizeof(Key)*n));
    auto peers = static_cast<const Neighbours *>(mapped(path+"peers", sizeof(Neighbours)*n));
    auto reverse = static_cast<const Byte *>(mapped(path+"reverse", 3*n));
    auto ports = static_cast<const Byte *>(mapped(path+"ports", 3*n));
    auto core = static_cast<const Byte *>(mapped(path+"core", n));
    auto override = static_cast<const Byte *>(mapped(path+"loads", n));
    auto rows = static_cast<Byte *>(mapped(path+"readings", Key(n)*width, true));
    Table table(argv[2]);
    Run source(n, seed, peers, reverse, ports, core, keys, rows, table);
    source.initialize();
    for (Id at = 0; at < n; ++at) {
        if (override[at] == 255) continue;
        if (override[at] > 2) throw std::runtime_error("Unknown sealed load");
        auto row = source.row(at);
        row[0] = row[1] = override[at];
        row[2] = (override[at] == 1);
    }
    source.settle();
    source.acquire();
    return 0;
} catch (const std::exception &error) {
    std::cerr << error.what() << "\n";
    return 1;
}
