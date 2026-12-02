// Execute one admissible scheduling policy of Reciprocal Seam v3. Each local
// update reads only the receiver's and its enrolled peers' previous versions.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

template<typename T>
std::vector<T> read_array(const std::string& path, size_t count) {
    std::ifstream in(path, std::ios::binary);
    std::vector<T> result(count);
    if (!in.read(reinterpret_cast<char*>(result.data()), count * sizeof(T)) ||
        in.peek() != std::char_traits<char>::eof()) {
        throw std::runtime_error("Input size mismatch: " + path);
    }
    return result;
}

struct Snapshot {
    std::vector<uint64_t> known, one, two;
    explicit Snapshot(size_t count) : known(count), one(count), two(count) {}
};

void execute(size_t n, const char* peer_path, const char* origin_path, const char* output_path) {
    const uint16_t unreachable = std::numeric_limits<uint16_t>::max();
    const auto peers = read_array<int32_t>(peer_path, 3*n);
    const auto measured = read_array<uint8_t>(origin_path, n);
    const size_t words = (n+63)/64;
    Snapshot current(n*words), next(n*words);
    std::vector<uint16_t> receipts(n*n, unreachable);
    std::vector<bool> sealed(n, false);
    for (size_t owner=0; owner<n; ++owner) {
        const auto position = owner*words + owner/64;
        const uint64_t bit = uint64_t(1) << (owner%64);
        current.known[position] = bit;
        if (measured[owner] > 2) throw std::runtime_error("Invalid source load");
        if (measured[owner] == 1) current.one[position] = bit;
        if (measured[owner] == 2) current.two[position] = bit;
        receipts[owner*n+owner] = (measured[owner] << 2) | 3;
        for (unsigned s=0; s<3; ++s) {
            auto peer = peers[owner*3+s];
            if (peer < -1 || (peer >= 0 && (size_t(peer) >= n || size_t(peer) == owner)))
                throw std::runtime_error("Invalid enrolled peer");
        }
    }
    size_t updates=0, closures=0;
    for (size_t version=1; closures<n; ++version) {
        next = current;
        for (size_t owner=0; owner<n; ++owner) {
            if (sealed[owner]) continue;
            bool changed = false;
            for (unsigned slot=0; slot<3; ++slot) {
                const int32_t peer = peers[owner*3+slot];
                if (peer < 0) continue;
                for (size_t w=0; w<words; ++w) {
                    const size_t here=owner*words+w, there=size_t(peer)*words+w;
                    uint64_t arrivals = current.known[there] & ~next.known[here];
                    if (!arrivals) continue;
                    if (version>=4095) throw std::runtime_error("Archive version overflow");
                    changed = true;
                    next.known[here] |= arrivals;
                    next.one[here] |= arrivals & current.one[there];
                    next.two[here] |= arrivals & current.two[there];
                    while (arrivals) {
                        const unsigned shift = __builtin_ctzll(arrivals);
                        const uint64_t bit = uint64_t(1) << shift;
                        const size_t origin = 64*w+shift;
                        const unsigned value = unsigned(bool(next.one[here] & bit))
                                             + 2*unsigned(bool(next.two[here] & bit));
                        if (origin>=n || value!=measured[origin] || receipts[owner*n+origin]!=unreachable)
                            throw std::runtime_error("Inconsistent local transfer");
                        receipts[owner*n+origin] = uint16_t((version<<4) | (value<<2) | slot);
                        arrivals &= arrivals-1;
                    }
                }
            }
            if (changed) ++updates;
            else { sealed[owner]=true; ++closures; }
        }
        std::swap(current,next);
    }
    std::ofstream out(output_path,std::ios::binary);
    if (!out.write(reinterpret_cast<const char*>(receipts.data()),receipts.size()*sizeof(uint16_t)))
        throw std::runtime_error("Could not write observer receipt array");
    std::cout << updates << " " << closures << "\n";
}

int main(int argc,char** argv) try {
    if (argc!=5) throw std::runtime_error("Usage: scheduled OWNERS PEERS.i32 READINGS.u8 OUT.u16");
    uint16_t one=1;
    if (*reinterpret_cast<uint8_t*>(&one)!=1) throw std::runtime_error("Little-endian host required");
    const auto n = std::stoull(argv[1]);
    if (!n || n>65535) throw std::runtime_error("Unsupported owner count");
    execute(n,argv[2],argv[3],argv[4]);
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << "\n";
    return 1;
}
