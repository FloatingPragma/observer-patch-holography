#include <algorithm>
#include <array>
#include <atomic>
#include <barrier>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <thread>
#include <utility>
#include <vector>
#if defined(__ARM_FEATURE_SHA3) && !defined(OPH_LSS_SCALAR_SHAKE)
#include <arm_neon.h>
#endif

namespace {
using Byte = std::uint8_t;
using Short = std::uint16_t;
using Word = std::uint32_t;
using Lane = std::uint64_t;
using Key = std::array<Lane, 14>;

constexpr unsigned ports = 12;
constexpr unsigned seams = 30;
constexpr unsigned banks = 33;
constexpr unsigned shots = 8;
constexpr unsigned book_lanes = 17;
constexpr double scale = 0x1p-53;
constexpr std::array<Lane, 24> constants = {
    0x0000000000000001, 0x0000000000008082, 0x800000000000808a,
    0x8000000080008000, 0x000000000000808b, 0x0000000080000001,
    0x8000000080008081, 0x8000000000008009, 0x000000000000008a,
    0x0000000000000088, 0x0000000080008009, 0x000000008000000a,
    0x000000008000808b, 0x800000000000008b, 0x8000000000008089,
    0x8000000000008003, 0x8000000000008002, 0x8000000000000080,
    0x000000000000800a, 0x800000008000000a, 0x8000000080008081,
    0x8000000000008080, 0x0000000080000001, 0x8000000080008008,
};
constexpr std::array<int, 25> offsets = {
     0,  1, 62, 28, 27,
    36, 44,  6, 55, 20,
     3, 10, 43, 25, 39,
    41, 45, 15, 21,  8,
    18,  2, 61, 56, 14,
};

#if defined(__ARM_FEATURE_SHA3) && !defined(OPH_LSS_SCALAR_SHAKE)
template <int Offset>
uint64x2_t rotate_xor(const uint64x2_t state, const uint64x2_t correction) {
    return vxarq_u64(state, correction, (64 - Offset) % 64);
}

template <std::size_t... Index>
void rho_pi(const std::array<uint64x2_t, 25>& state,
            const std::array<uint64x2_t, 5>& correction,
            std::array<uint64x2_t, 25>& shuffled,
            std::index_sequence<Index...>) {
    ((shuffled[Index / 5 + 5 * ((2 * (Index % 5) + 3 * (Index / 5)) % 5)] =
          rotate_xor<offsets[Index]>(state[Index], correction[Index % 5])),
     ...);
}

void permute(std::array<Lane, 25>& state) {
    std::array<uint64x2_t, 25> lanes;
    for (unsigned i = 0; i < lanes.size(); ++i)
        lanes[i] = vdupq_n_u64(state[i]);
    for (const Lane constant : constants) {
        std::array<uint64x2_t, 5> parity, correction;
        std::array<uint64x2_t, 25> shuffled;
        for (unsigned x = 0; x < 5; ++x)
            parity[x] = veor3q_u64(veor3q_u64(lanes[x], lanes[x + 5], lanes[x + 10]),
                                   lanes[x + 15], lanes[x + 20]);
        for (unsigned x = 0; x < 5; ++x)
            correction[x] = vrax1q_u64(parity[(x + 4) % 5], parity[(x + 1) % 5]);
        rho_pi(lanes, correction, shuffled, std::make_index_sequence<25>{});
        for (unsigned y = 0; y < 25; y += 5)
            for (unsigned x = 0; x < 5; ++x)
                lanes[y + x] = vbcaxq_u64(
                    shuffled[y + x], shuffled[y + (x + 2) % 5], shuffled[y + (x + 1) % 5]);
        lanes[0] = veorq_u64(lanes[0], vdupq_n_u64(constant));
    }
    for (unsigned i = 0; i < lanes.size(); ++i)
        state[i] = vgetq_lane_u64(lanes[i], 0);
}
#else
void permute(std::array<Lane, 25>& state) {
    for (const Lane constant : constants) {
        std::array<Lane, 5> parity;
        std::array<Lane, 25> shuffled;
        for (unsigned x = 0; x < 5; ++x)
            parity[x] = state[x] ^ state[x + 5] ^ state[x + 10] ^
                        state[x + 15] ^ state[x + 20];
        for (unsigned x = 0; x < 5; ++x) {
            const Lane correction = parity[(x + 4) % 5] ^
                                    std::rotl(parity[(x + 1) % 5], 1);
            for (unsigned y = 0; y < 5; ++y) {
                const unsigned index = x + 5 * y;
                shuffled[y + 5 * ((2 * x + 3 * y) % 5)] =
                    std::rotl(state[index] ^ correction, offsets[index]);
            }
        }
        for (unsigned y = 0; y < 25; y += 5)
            for (unsigned x = 0; x < 5; ++x)
                state[y + x] = shuffled[y + x] ^
                               (~shuffled[y + (x + 1) % 5] &
                                  shuffled[y + (x + 2) % 5]);
        state[0] ^= constant;
    }
}
#endif

std::array<Lane, 25> draw(const Key& key, const Word sweep, const Byte family,
                          const Byte slot) {
    // SHAKE256 with the 107-byte addressed message padded to one rate block.
    std::array<Lane, 25> state{};
    std::copy(key.begin(), key.end(), state.begin());
    state[6] |= (static_cast<Lane>(__builtin_bswap32(sweep)) << 8) |
                 (static_cast<Lane>(family) << 40) |
                 (static_cast<Lane>(slot) << 48);
    state[16] = Lane{1} << 63;
    permute(state);
    return state;
}

double uniform(const Lane value) {
    return static_cast<double>(__builtin_bswap64(value) >> 11) * scale;
}

struct Stock {
    double a = 1.0;
    double b = 0.0;
    double c = 0.0;
};

double dot(const Stock& left, const Stock& right) {
    return left.a * right.a + left.b * right.b + left.c * right.c;
}

Stock apply(const double* matrix, const Stock& stock) {
    return {
        matrix[0] * stock.a + matrix[1] * stock.b + matrix[2] * stock.c,
        matrix[3] * stock.a + matrix[4] * stock.b + matrix[5] * stock.c,
        matrix[6] * stock.a + matrix[7] * stock.b + matrix[8] * stock.c,
    };
}

unsigned sector(const Short word, const unsigned port) {
    return (word >> port) & 1;
}

Byte compare(Stock& left, Stock& right, const unsigned p, const unsigned q,
             const unsigned left_sector, const unsigned right_sector,
             const Key& key, const Word sweep, const Byte family, const Byte slot,
             const double* rotations, const bool native, double& margin) {
    const double overlap = left_sector == right_sector ? dot(left, right) : 0.0;
    const double probability = std::clamp((1.0 - overlap * overlap) * 0.5, 0.0, 1.0);
    const auto tape = draw(key, sweep, family, slot);
    Byte negative = 0;
    for (unsigned shot = 0; shot < shots; ++shot) {
        const double delta = uniform(tape[shot]) - probability;
        margin = std::min(margin, std::abs(delta));
        negative |= static_cast<Byte>((delta < 0.0) << shot);
    }
    const unsigned count = std::popcount(negative);
    if (native && count) {
        const double* rotation = rotations + ((p * ports + q) * 8 + count - 1) * 18;
        left = apply(rotation + left_sector * 9, left);
        right = apply(rotation + right_sector * 9, right);
    }
    return negative;
}

struct Edge {
    Word left;
    Word right;
    Word fields;
};

struct Metrics {
    double margin = 1.0;
    double norm_error = 0.0;
    double sector_error = 0.0;
};
}  // namespace

extern "C" const char* lss202_backend() {
#if defined(__ARM_FEATURE_SHA3) && !defined(OPH_LSS_SCALAR_SHAKE)
    return "arm-sha3";
#else
    return "portable-sha3";
#endif
}

extern "C" void lss202_draw(const Lane* key, const Word sweep, const Byte family,
                            const Byte slot, double* uniforms) {
    Key fixed;
    std::copy_n(key, fixed.size(), fixed.begin());
    auto tape = draw(fixed, sweep, family, slot);
    const unsigned first = family == 2 ? book_lanes : shots;
    for (unsigned k = 0; k < first; ++k)
        uniforms[k] = uniform(tape[k]);
    if (family == 2) {
        permute(tape);
        for (unsigned k = book_lanes; k < 24; ++k)
            uniforms[k] = uniform(tape[k - book_lanes]);
    }
}

extern "C" int lss202_evolve(
    const Word n, const Word core, const Word sweeps, const unsigned workers,
    const bool native, const Lane* keys, const Short* sectors, const Byte* seams_by_index,
    const Word* edges, const Word* active_cells, const Word* active_edges,
    const Word* core_by_owner, const Word* owner_by_core, const double* rotations,
    Byte* record, Short* readers, double* report) {
    try {
        std::vector<Stock> stock(static_cast<std::size_t>(n) * ports);
        std::vector<Metrics> metrics(workers);
        std::barrier phase(workers);
        std::atomic<int> started(0);
        std::vector<std::thread> threads;
        threads.reserve(workers - 1);
        const auto boundary = [workers](const Word count, const unsigned worker) {
            return static_cast<Word>(static_cast<Lane>(count) * worker / workers);
        };
        const auto run = [&](const unsigned worker) {
            auto& measured = metrics[worker];
            const Word first_reader = boundary(core, worker);
            const Word last_reader = boundary(core, worker + 1);
            for (Word sweep = 0; sweep < sweeps; ++sweep) {
                Byte* bank = record + static_cast<std::size_t>(sweep) * core * banks;
                Short* click = readers + static_cast<std::size_t>(sweep) * core * 2;
                for (Word owner = boundary(active_cells[sweep], worker);
                     owner < boundary(active_cells[sweep], worker + 1); ++owner) {
                    auto* local = &stock[static_cast<std::size_t>(owner) * ports];
                    Key key;
                    std::copy_n(keys + static_cast<std::size_t>(owner) * 14, 14, key.begin());
                    const auto label = sectors[owner];
                    const Word row = core_by_owner[owner];
                    for (unsigned step = 0; step < seams; ++step) {
                        const unsigned slot = (sweep & 1) ? seams - 1 - step : step;
                        const unsigned p = seams_by_index[2 * slot];
                        const unsigned q = seams_by_index[2 * slot + 1];
                        const auto mask = compare(
                            local[p], local[q], p, q, sector(label, p), sector(label, q),
                            key, sweep, 0, slot, rotations, native, measured.margin);
                        if (row < core)
                            bank[static_cast<std::size_t>(row) * banks + slot] = mask;
                    }
                }
                phase.arrive_and_wait();
                for (Word index = boundary(active_edges[sweep], worker);
                     index < boundary(active_edges[sweep], worker + 1); ++index) {
                    const Word* row = edges + static_cast<std::size_t>(index) * 3;
                    const Edge edge{row[0], row[1], row[2]};
                    const Byte left_slot = edge.fields & 255;
                    const Byte p = (edge.fields >> 8) & 255;
                    const Byte right_slot = (edge.fields >> 16) & 255;
                    const Byte q = edge.fields >> 24;
                    Key key;
                    std::copy_n(keys + static_cast<std::size_t>(edge.left) * 14, 14,
                                key.begin());
                    const auto mask = compare(
                        stock[static_cast<std::size_t>(edge.left) * ports + p],
                        stock[static_cast<std::size_t>(edge.right) * ports + q], p, q,
                        sector(sectors[edge.left], p), sector(sectors[edge.right], q),
                        key, sweep, 1, left_slot, rotations, native, measured.margin);
                    if (core_by_owner[edge.left] < core)
                        bank[static_cast<std::size_t>(core_by_owner[edge.left]) * banks +
                             seams + left_slot] = mask;
                    if (core_by_owner[edge.right] < core)
                        bank[static_cast<std::size_t>(core_by_owner[edge.right]) * banks +
                             seams + right_slot] = mask;
                }
                phase.arrive_and_wait();
                for (Word row = first_reader; row < last_reader; ++row) {
                    const Word owner = owner_by_core[row];
                    const auto* local = &stock[static_cast<std::size_t>(owner) * ports];
                    Key key;
                    std::copy_n(keys + static_cast<std::size_t>(owner) * 14, 14, key.begin());
                    auto tape = draw(key, sweep, 2, 0);
                    Short click_a = 0, click_b = 0;
                    std::array<double, ports> probability;
                    for (unsigned p = 0; p < ports; ++p)
                        probability[p] = std::clamp(1.0 - local[p].a * local[p].a, 0.0, 1.0);
                    for (unsigned k = 0; k < 2 * ports; ++k) {
                        if (k == book_lanes)
                            permute(tape);
                        const unsigned p = k % ports;
                        const double delta = uniform(tape[k % book_lanes]) - probability[p];
                        measured.margin = std::min(measured.margin, std::abs(delta));
                        (k < ports ? click_a : click_b) |= static_cast<Short>((delta < 0.0) << p);
                    }
                    click[static_cast<std::size_t>(row) * 2] = click_a;
                    click[static_cast<std::size_t>(row) * 2 + 1] = click_b;
                }
                phase.arrive_and_wait();
            }
            for (Word row = first_reader; row < last_reader; ++row) {
                const Word owner = owner_by_core[row];
                for (unsigned p = 0; p < ports; ++p) {
                    const Stock& local = stock[static_cast<std::size_t>(owner) * ports + p];
                    const double error = std::abs(dot(local, local) - 1.0);
                    measured.norm_error = std::max(measured.norm_error, error);
                    if (sector(sectors[owner], p))
                        measured.sector_error = std::max(measured.sector_error, error);
                }
            }
        };
        try {
            for (unsigned worker = 1; worker < workers; ++worker)
                threads.emplace_back([&, worker] {
                    started.wait(0);
                    if (started.load() > 0)
                        run(worker);
                });
        } catch (...) {
            started.store(-1);
            started.notify_all();
            for (auto& thread : threads)
                thread.join();
            throw;
        }
        started.store(1);
        started.notify_all();
        run(0);
        for (auto& thread : threads)
            thread.join();
        report[0] = 1.0;
        report[1] = report[2] = 0.0;
        for (const auto& measured : metrics) {
            report[0] = std::min(report[0], measured.margin);
            report[1] = std::max(report[1], measured.norm_error);
            report[2] = std::max(report[2], measured.sector_error);
        }
        return 0;
    } catch (...) {
        return 1;
    }
}
