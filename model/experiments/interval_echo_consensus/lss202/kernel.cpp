// Exact event-time reduction of the registered sharp Interval Echo service.
// Ports change only from extremes to 1, and gateways have first priority.
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <cstring>
#include <openssl/sha.h>

static constexpr char domain[] = "oph.strict.wide.v1/20261126/";

static SHA256_CTX owner_prefix(const char* addresses, int width, int owner) {
    SHA256_CTX prefix;
    SHA256_Init(&prefix);
    SHA256_Update(&prefix, domain, sizeof(domain) - 1);
    SHA256_Update(&prefix, addresses + uint64_t(owner) * width, width);
    return prefix;
}

static unsigned first_offer(const SHA256_CTX& prefix, unsigned slot,
                            unsigned after, unsigned cutoff) {
    char suffix[24];
    suffix[0] = '/';
    char* end = std::to_chars(suffix + 1, suffix + sizeof(suffix), slot).ptr;
    *end++ = '/';
    for (unsigned tick = after + 1; tick <= cutoff; ++tick) {
        auto hash = prefix;
        const auto length = std::to_chars(end, suffix + sizeof(suffix), tick).ptr - suffix;
        SHA256_Update(&hash, suffix, length);
        unsigned char digest[32];
        SHA256_Final(digest, &hash);
        if ((digest[7] & 3) == 0) return tick;
    }
    return cutoff + 1;
}

extern "C" void intervals_initial(int count, const char* addresses,
                                   int width, uint16_t* masks) {
    static constexpr char suffix[] = "/initial/0";
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < count; ++i) {
        auto hash = owner_prefix(addresses, width, i);
        SHA256_Update(&hash, suffix, sizeof(suffix) - 1);
        unsigned char digest[32];
        SHA256_Final(digest, &hash);
        masks[i] = (unsigned(digest[6] & 15) << 8) | digest[7];
    }
}

extern "C" void intervals_history(int count, const char* addresses, int width,
                                   const int32_t* owners, const int32_t* neighbors,
                                   const uint8_t* gateways, const uint8_t* internal,
                                   const uint16_t* masks, unsigned cutoff,
                                   uint16_t* rounds, uint8_t* partners) {
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < count; ++i) {
        const int owner = owners[i];
        const unsigned mask = masks[owner];
        const auto prefix = owner_prefix(addresses, width, owner);
        unsigned end[12] = {}, clear[12] = {};
        auto* mate = partners + uint64_t(i) * 12;
        std::fill_n(mate, 12, uint8_t(15));
        for (int j = 0; j < 3; ++j) {
            const uint64_t k = uint64_t(i) * 3 + j;
            const int neighbor = neighbors[k];
            const unsigned p = gateways[k] & 15, q = gateways[k] >> 4;
            if ((((mask >> p) ^ (masks[neighbor] >> q)) & 1) == 0) continue;
            const auto anchor = owner < neighbor ? prefix : owner_prefix(addresses, width, neighbor);
            end[p] = clear[p] = first_offer(anchor, 32 + (owner < neighbor ? p : q), 0, cutoff);
            mate[p] = 12;
        }
        for (unsigned rank = 0; rank < 30; ++rank) {
            const unsigned a = internal[2 * rank], b = internal[2 * rank + 1];
            if ((((mask >> a) ^ (mask >> b)) & 1) == 0) continue;
            unsigned death;
            if (end[a] || end[b]) {
                // An initially ready seam disappears at its first consumed endpoint.
                death = !end[b] || (end[a] && end[a] < end[b]) ? end[a] : end[b];
            } else {
                death = first_offer(prefix, rank, std::max(clear[a], clear[b]), cutoff);
                end[a] = end[b] = death;
                mate[a] = b;
                mate[b] = a;
            }
            clear[a] = std::max(clear[a], death);
            clear[b] = std::max(clear[b], death);
        }
        for (int p = 0; p < 12; ++p) {
            const bool accepted = end[p] > 0 && end[p] <= cutoff;
            rounds[uint64_t(i) * 12 + p] = accepted ? end[p] : 0;
            if (!accepted) mate[p] = 15;
        }
    }
}
