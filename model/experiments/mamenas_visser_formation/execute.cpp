#include "records.hpp"

void internal(const Tables &t, U64 seed, U32 c, byte *row) {
  unsigned word = unsigned(random_word(seed, c, 0) & 4095);
  byte h[12]{};
  U32 signs = 0, detectors = 0;
  for (unsigned i = 0; i < 30; ++i) {
    auto a = t.edges[i][0], b = t.edges[i][1];
    unsigned sa = (word >> a) & 1, sb = (word >> b) & 1;
    U64 cut = sa == sb ? t.negative[i][sa][h[a]][h[b]] : scale / 2;
    if (draw(seed, c, 1 + i, cut)) {
      signs |= U32(1) << i;
      h[a] |= t.bit[i][0];
      h[b] |= t.bit[i][1];
    }
  }
  for (unsigned p = 0; p < 12; ++p) {
    U64 cut = t.click[p][(word >> p) & 1][h[p]];
    detectors |= U32(draw(seed, c, 32 + p, cut)) << p;
    detectors |= U32(draw(seed, c, 48 + p, cut)) << (p + 12);
  }
  store_le(row, 2, word);
  store_le(row + 2, 4, signs);
  store_le(row + 6, 3, detectors);
}

void external(const Tables &t, U64 seed, unsigned level, U32 c,
              const byte *gates, const byte *rows, byte *result) {
  const byte *mine = rows + size_t(c) * 9;
  U32 myword = load_le(mine, 2), mysigns = load_le(mine + 2, 4);
  for (unsigned j = 0; j < 3; ++j) {
    auto g = peer(t, level, c, j);
    byte pair = gates[size_t(c) * 3 + j];
    unsigned p = pair & 15, q = pair >> 4;
    if (p >= 12 || q >= 12 ||
        gates[size_t(g.cell) * 3 + g.slot] != byte((p << 4) | q))
      throw std::runtime_error("Nonreciprocal native gateway");
    const byte *theirs = rows + size_t(g.cell) * 9;
    unsigned s = (myword >> p) & 1, other = (load_le(theirs, 2) >> q) & 1;
    auto u = t.state[p][s][history(t, p, mysigns)];
    auto v = t.state[q][other][history(t, q, load_le(theirs + 2, 4))];
    double overlap = s == other ? dot(u, v) : 0.;
    U64 cut = cutoff((1. - overlap * overlap) / 2);
    bool lower = c < g.cell;
    auto turn = lower ? t.turns[p][q][s] : t.turns[q][p][s];
    unsigned steps = 0, output = 0;
    for (unsigned visit = 0; visit < 4; ++visit) {
      if (draw(seed, lower ? c : g.cell, 80 + 4 * (lower ? j : g.slot) + visit,
               cut)) {
        output |= 1u << visit;
        ++steps;
      }
      if (visit == 0 || visit == 3) {
        double x = dot(turn[steps][0], u);
        U64 meter = cutoff(1. - x * x);
        unsigned shift = (visit == 0) ? 4 : 6;
        unsigned tag = 112 + 4 * j + (visit == 0 ? 0 : 2);
        output |= unsigned(draw(seed, c, tag, meter)) << shift;
        output |= unsigned(draw(seed, c, tag + 1, meter)) << (shift + 1);
      }
    }
    result[j] = byte(output);
  }
}

int main(int argc, char **argv) {
  try {
    if (argc != 5)
      throw std::runtime_error(
          "usage: execute folder level internal|external workers");
    std::string folder = argv[1], phase = argv[3];
    int level = std::stoi(argv[2]), workers = std::stoi(argv[4]);
    if (level < 0 || level > 13 || workers < 1 || workers > 128 ||
        (phase != "internal" && phase != "external"))
      throw std::runtime_error("Invalid execution domain");
    U64 count = 20ull << (2 * level), seed = 2026112900ull + level;
    std::string prefix = folder + "/L" + std::to_string(level);
    auto t = std::make_unique<Tables>(folder + "/tables.bin");
    bool first = phase == "internal";
    FileMap result(prefix + "." + phase + ".tmp", count * (first ? 9 : 3),
                   true);
    std::unique_ptr<FileMap> gate, rows;
    if (!first) {
      gate = std::make_unique<FileMap>(prefix + ".gates", count * 3, false);
      rows = std::make_unique<FileMap>(prefix + ".internal", count * 9, false);
    }
    std::atomic<U64> cursor{0};
    std::atomic<bool> failed{false};
    std::vector<std::thread> pool;
    for (int i = 0; i < workers; ++i)
      pool.emplace_back([&] {
        try {
          while (!failed) {
            U64 a = cursor.fetch_add(32768);
            if (a >= count)
              break;
            U64 b = std::min(count, a + 32768);
            for (U64 c = a; c < b; ++c) {
              if (first)
                internal(*t, seed, c, result.data + 9 * c);
              else
                external(*t, seed, level, c, gate->data, rows->data,
                         result.data + 3 * c);
            }
          }
        } catch (const std::exception &e) {
          failed = true;
          std::cerr << e.what() << "\n";
        }
      });
    for (auto &w : pool)
      w.join();
    if (failed)
      throw std::runtime_error("Incomplete pass");
    result.flush();
    auto final = prefix + "." + phase;
    if (link((final + ".tmp").c_str(), final.c_str()) ||
        unlink((final + ".tmp").c_str()))
      throw std::runtime_error("Could not publish completed pass");
    std::cout << "L" << level << " " << phase << " " << count << " complete\n";
    return 0;
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
