#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    const int bytes = std::stoi(argv[2]);
    if (bytes != 7 && bytes != 9) return 2;
    std::ifstream source(argv[1], std::ios::binary);
    if (!source) return 3;
    std::vector<unsigned char> block((1U << 18) * bytes);
    std::array<unsigned, 4096> cardinality{};
    for (unsigned i = 1; i < cardinality.size(); ++i)
        cardinality[i] = cardinality[i >> 1] + (i & 1);
    std::uint64_t cells = 0, a = 0, b = 0, both = 0;
    while (source) {
        source.read(reinterpret_cast<char*>(block.data()), block.size());
        const auto length = source.gcount();
        if (length % bytes != 0) throw std::runtime_error("incomplete cell");
        for (std::streamsize row = 0; row < length; row += bytes) {
            const auto* p = block.data() + row + bytes - 3;
            const unsigned left = p[0] | ((p[1] & 15U) << 8);
            const unsigned right = (p[1] >> 4) | (p[2] << 4);
            a += cardinality[left]; b += cardinality[right];
            both += cardinality[left & right]; ++cells;
        }
    }
    if (!source.eof()) return 4;
    std::cout << cells << " " << 12*cells-a-b+both << " " << b-both
              << " " << a-both << " " << both << "\n";
}
