#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace {
struct Components {
    // A zero entry is inactive. Negative entries are root sizes. Other
    // entries are parent row plus one.
    std::vector<int32_t> parent;

    explicit Components(std::size_t count) : parent(count) {}

    int32_t root(int32_t node) {
        int32_t end = node;
        while (parent[end] > 0) end = parent[end] - 1;
        while (node != end) {
            int32_t next = parent[node] - 1;
            parent[node] = end + 1;
            node = next;
        }
        return end;
    }

    bool join(int32_t left, int32_t right) {
        auto a = root(left);
        auto b = root(right);
        if (a == b) return false;
        if (parent[a] > parent[b]) std::swap(a, b);
        parent[a] += parent[b];
        parent[b] = a + 1;
        return true;
    }
};
}  // namespace

extern "C" int scan_gates(
    uint32_t owners, const uint16_t* words, const int32_t* peers,
    const uint8_t* reciprocal, const uint8_t* ports, const uint16_t* connected,
    uint32_t sector, uint64_t* totals, int32_t* witnesses, uint32_t witness_count
) {
    if (owners > std::numeric_limits<int32_t>::max() / 3 || sector > 1) return 1;
    try {
        const auto size = 3 * owners;
        Components groups(size);
        uint64_t endpoints = 0;
        uint64_t local_links = 0;
        for (uint32_t owner = 0; owner < owners; ++owner) {
            const uint16_t word = words[owner];
            if (word >= 4096) continue;
            for (uint32_t slot = 0; slot < 3; ++slot) {
                const auto row = 3 * owner + slot;
                const int32_t other = peers[row];
                if (other < 0 || words[other] >= 4096) continue;
                const auto back = 3 * other + reciprocal[row];
                if (((word >> ports[row]) & 1) != sector ||
                    ((words[other] >> ports[back]) & 1) != sector) continue;
                groups.parent[row] = -1;
                ++endpoints;
                const auto local = connected[12 * word + ports[row]];
                for (uint32_t earlier = 0; earlier < slot; ++earlier) {
                    const auto sibling = 3 * owner + earlier;
                    if (groups.parent[sibling] && ((local >> ports[sibling]) & 1)) {
                        local_links += groups.join(row, sibling);
                    }
                }
            }
        }

        uint64_t gateways = 0;
        uint64_t cycles = 0;
        for (uint32_t row = 0; row < size; ++row) {
            if (!groups.parent[row]) continue;
            const auto other = static_cast<uint32_t>(peers[row]);
            if (row / 3 >= other) continue;
            const auto back = 3 * other + reciprocal[row];
            if (!groups.parent[back] || peers[back] != static_cast<int32_t>(row / 3)) return 2;
            ++gateways;
            if (!groups.join(row, back)) {
                if (cycles < witness_count) witnesses[cycles] = row;
                ++cycles;
            }
        }

        uint64_t components = 0;
        int32_t largest = -1;
        for (uint32_t row = 0; row < size; ++row) {
            if (groups.parent[row] >= 0) continue;
            ++components;
            if (largest < 0 || groups.parent[row] < groups.parent[largest]) largest = row;
        }
        if (2 * gateways != endpoints || local_links + gateways + components != endpoints + cycles) return 3;
        totals[0] = endpoints;
        totals[1] = local_links;
        totals[2] = gateways;
        totals[3] = components;
        totals[4] = cycles;
        totals[5] = largest < 0 ? 0 : -groups.parent[largest];
        totals[6] = largest < 0 ? size : largest;
        return 0;
    } catch (...) {
        return 4;
    }
}
