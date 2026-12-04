// Verify the load readouts on one predecessor-closed primary Book.
// Cut geometry and prepared loads are provided by the archived aperture audit.
// Terminal bookings and dependency-rank numbering are deliberately not scored.
#define main native_release_main
#include "coupled_run.cpp"
#undef main

int main(int argc, char **argv) try {
    if (argc != 6) throw std::runtime_error("Expected cut, table, owners, seed, preparations");
    const std::string root = std::string(argv[1]) + "/";
    const Id n = std::stoul(argv[3]);
    const Key seed = std::stoull(argv[4]);
    const size_t m = std::stoull(argv[5]);
    if (!n || !m) throw std::runtime_error("Empty comparison");
    Table table(argv[2]);
    auto keys = static_cast<const Key *>(mapped(root+"keys", sizeof(Key)*n));
    auto links = static_cast<const Neighbours *>(mapped(root+"links", sizeof(Neighbours)*n));
    auto back = static_cast<const Byte *>(mapped(root+"reverse", 3*n));
    auto ports = static_cast<const Byte *>(mapped(root+"ports", 3*n));
    auto settings = static_cast<const Byte *>(mapped(root+"loads", n*m));
    std::vector<Byte> rows(n*width);
    std::ofstream out(root+"replies", std::ios::binary | std::ios::trunc);
    for (size_t k=0; k<m; ++k) {
        Run comparison(n, seed, links, back, ports, nullptr, keys, rows.data(), table);
        comparison.initialize();
        for (Id i=0; i<n; ++i) {
            const auto load = settings[k*n+i];
            if (load == 255) continue;
            if (load > 2) throw std::runtime_error("Invalid load");
            auto target = comparison.row(i);
            target[0] = target[1] = load;
            target[2] = load == 1;
        }
        comparison.settle();
        out.write(reinterpret_cast<const char *>(rows.data()), rows.size());
    }
    if (!out) throw std::runtime_error("Could not write primary comparisons");
    return 0;
} catch (const std::exception &err) {
    std::cerr << err.what() << "\n";
    return 1;
}
