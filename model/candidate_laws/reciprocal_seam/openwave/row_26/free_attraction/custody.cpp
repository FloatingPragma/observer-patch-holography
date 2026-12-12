// Change only two sealed inputs before primary service. The baseline
// must recover the complete archived detector table, byte for byte.
#define main coupled_release_main
#include "coupled_run.cpp"
#undef main

int main(int argc, char **argv) try {
    if (argc != 3) throw std::runtime_error("expected input directory and seed");
    constexpr Id n = 80;
    const std::string dir = std::string(argv[1]) + "/";
    auto graph = static_cast<const Neighbours *>(mapped(dir+"neighbors", sizeof(Neighbours)*n));
    auto reverse = static_cast<const Byte *>(mapped(dir+"reverse", 3*n));
    auto mouths = static_cast<const Byte *>(mapped(dir+"mouths", 3*n));
    auto out = static_cast<Byte *>(mapped(dir+"records", 4*Key(n)*width, true));
    Table table(dir + "tables");
    for (unsigned mask=0; mask<4; ++mask) {
        Run run(n, std::stoull(argv[2]), graph, reverse, mouths, nullptr, nullptr,
                out + mask*Key(n)*width, table);
        run.initialize();
        if (mask & 1) {
            if (run.ballot[11] <= run.ballot[13] || run.ballot[13] == 0)
                throw std::runtime_error("different ballot order");
            run.ballot[11] = run.ballot[13]-1;
            store64(run.row(11)+14, run.ballot[11]);
        }
        if (mask & 2) {
            unsigned slot=0;
            while (slot<3 && graph[10][slot]!=11) ++slot;
            if (slot==3) throw std::runtime_error("missing target seam");
            run.row(10)[7] &= ~(1u << slot);
        }
        run.settle();
        run.acquire();
    }
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
}
