// Replay the frozen source, varying one endpoint's sealed consent before settlement.
#define main coupled_command_main
#include "coupled_run.cpp"
#undef main

extern "C" int replay_consent(const char* table_path, Id owners, Key seed,
                              const Neighbours* graph, const Byte* reverse,
                              const Byte* mouths, Id owner, unsigned slot, Byte* rows) {
    try {
        static const Table table(table_path);
        Run source(owners, seed, graph, reverse, mouths, nullptr, nullptr, rows, table);
        source.initialize();
        if (owner < owners) {
            if (slot >= 3 || !(source.row(owner)[7] & (1u << slot)))
                throw std::runtime_error("Requested consent was absent");
            source.row(owner)[7] &= ~(1u << slot);
        }
        source.settle();
        source.acquire();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
