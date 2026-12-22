// A retained marker commits its position after each move. Waiting for a move
// thins equal-rate incident edges uniformly and preserves their visit order.
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>

int main() {
    int n, starts, seed, targets[3];
    if (!(std::cin >> n >> starts >> seed >> targets[0] >> targets[1] >> targets[2])) return 1;
    std::vector<std::vector<int>> neighbors(n);
    for (auto& ports : neighbors) {
        int degree;
        if (!(std::cin >> degree) || degree < 1) return 1;
        ports.resize(degree);
        for (int& p : ports) if (!(std::cin >> p) || p < 0 || p >= n) return 1;
    }
    std::minstd_rand rng(seed);
    std::uint64_t outcomes[8]{}, moves = 0;
    for (int trial = 0; trial < starts; ++trial) {
        int port = 0, mask = 0;
        do {
            const auto& options = neighbors[port];
            // Rejection sampling has the same stream on every C++ library.
            unsigned size = options.size(), span = rng.max() - rng.min() + 1;
            unsigned draw;
            do { draw = rng() - rng.min(); } while (draw >= span - span % size);
            port = options[draw % size];
            ++moves;
            for (int j = 0; j < 3; ++j) if (port == targets[j]) mask |= 1 << j;
        } while (port != 0 && mask != 7);
        ++outcomes[mask];
    }
    std::cout << moves;
    for (auto total : outcomes) std::cout << ' ' << total;
    std::cout << '\n';
}
