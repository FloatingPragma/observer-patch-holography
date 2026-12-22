#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>

// Input is the archived nine-byte record for each cell at the first internal cut.
// Each output row begins with W (word) or H (minority port's five booking signs).
using Counts = std::array<std::uint64_t, 5>;

static std::uint32_t little(const unsigned char* p, unsigned bytes) {
    std::uint32_t value = 0;
    for (unsigned i = 0; i < bytes; ++i) value |= std::uint32_t(p[i]) << (8 * i);
    return value;
}

int main() {
    std::ios::sync_with_stdio(false);
    std::array<std::array<int, 5>, 12> incident{};
    for (auto& local : incident)
        for (auto& seam : local)
            if (!(std::cin >> seam) || seam < 0 || seam >= 30) return 2;
    if (std::cin.get() != '\n') return 2;

    std::array<Counts, 4096> words{};
    std::array<std::array<std::array<Counts, 32>, 12>, 2> minority{};
    std::array<int, 4096> markedPort;
    markedPort.fill(-1);
    for (int p = 0; p < 12; ++p) {
        markedPort[1 << p] = p;
        markedPort[4095 ^ (1 << p)] = p;
    }
    std::array<unsigned char, 9 * 65536> buffer{};
    while (std::cin) {
        std::cin.read(reinterpret_cast<char*>(buffer.data()), buffer.size());
        const auto bytes = std::cin.gcount();
        if (bytes % 9 != 0) return 3;
        for (std::streamsize offset = 0; offset < bytes; offset += 9) {
            const auto* cell = &buffer[offset];
            const unsigned word = little(cell, 2);
            const unsigned signs = little(cell + 2, 4);
            const unsigned clicks = little(cell + 6, 3);
            if (word >= 4096 || signs >= (1u << 30)) return 4;
            const unsigned a = clicks & 4095u, b = clicks >> 12;
            auto& w = words[word];
            ++w[0];
            w[1] += std::popcount(signs);
            w[2] += std::popcount(a);
            w[3] += std::popcount(b);
            w[4] += std::popcount(a & b);
            const int p = markedPort[word];
            if (p < 0) continue;
            unsigned history = 0;
            for (unsigned j = 0; j < 5; ++j)
                history |= ((signs >> incident[p][j]) & 1u) << j;
            auto& h = minority[(word >> p) & 1][p][history];
            ++h[0];
            h[1] += (a >> p) & 1;
            h[2] += (b >> p) & 1;
            h[3] += ((a & b) >> p) & 1;
        }
    }
    if (!std::cin.eof()) return 5;
    for (int word = 0; word < 4096; ++word) {
        std::cout << "W " << word;
        for (auto n : words[word]) std::cout << ' ' << n;
        std::cout << '\n';
    }
    for (int s = 0; s < 2; ++s)
        for (int p = 0; p < 12; ++p)
            for (int h = 0; h < 32; ++h) {
                std::cout << "H " << s << ' ' << p << ' ' << h;
                for (int j = 0; j < 4; ++j) std::cout << ' ' << minority[s][p][h][j];
                std::cout << '\n';
            }
}

