// Only committed labels, topology and two readers' bits enter the pattern
// census.
#include "records.hpp"

constexpr int shapes = 96, roles = shapes * 12, regions = 1280;
struct Layout {
  byte root[20][3][2], shape[4096];
  uint16_t role[4096][12];
  byte distance[12][12], pair_count[4096][4][2][64]{};
  explicit Layout(const std::string &folder) {
    std::ifstream f(folder + "/pattern_layout.bin", std::ios::binary);
    auto read = [&](auto &x) {
      f.read(reinterpret_cast<char *>(&x), sizeof(x));
    };
    read(root);
    read(shape);
    read(role);
    read(distance);
    if (!f || f.peek() != std::ifstream::traits_type::eof())
      throw std::runtime_error("Invalid reader charts");
    unsigned near[4][12]{};
    for (unsigned p = 0; p < 12; ++p)
      for (unsigned q = 0; q < 12; ++q)
        near[distance[p][q]][q] |= 1u << p;
    for (int early = 0; early < 4096; ++early)
      for (unsigned d = 0; d < 4; ++d)
        for (unsigned half = 0; half < 2; ++half) {
          auto a = pair_count[early][d][half];
          for (unsigned m = 1; m < 64; ++m) {
            unsigned q = 6 * half + __builtin_ctz(m);
            a[m] = a[m & (m - 1)] + __builtin_popcount(early & near[d][q]);
          }
        }
  }
};

struct Counts {
  // Exposures, both readers at first/second internal cut, both at both cuts.
  U64 sites[roles][4]{};
  U64 lag[shapes][4]{};
  // Unlike sectors, neighbor early hit, local early hit, local late hit.
  U64 gateways[shapes][2][16]{};
  // Cells, singletons, both internal first/second, both gateway first/second.
  U64 sky[regions][6]{};
  U64 gateway_types[regions][288][2]{};
  void add(const Counts &r) {
    for (int i = 0; i < roles; ++i)
      for (int j = 0; j < 4; ++j)
        sites[i][j] += r.sites[i][j];
    for (int s = 0; s < shapes; ++s) {
      for (int d = 0; d < 4; ++d)
        lag[s][d] += r.lag[s][d];
      for (int t = 0; t < 2; ++t)
        for (int j = 0; j < 16; ++j)
          gateways[s][t][j] += r.gateways[s][t][j];
    }
    for (int i = 0; i < regions; ++i)
      for (int j = 0; j < 6; ++j)
        sky[i][j] += r.sky[i][j];
    for (int i = 0; i < regions; ++i)
      for (int k = 0; k < 288; ++k)
        for (int t = 0; t < 2; ++t)
          gateway_types[i][k][t] += r.gateway_types[i][k][t];
  }
};
U32 both(const byte *r) {
  U32 pair = load_le(r, 3);
  return (pair & (pair >> 12)) & 4095;
}
int main(int argc, char **argv) {
  try {
    if (argc != 4)
      throw std::runtime_error("usage: patterns folder level workers");
    std::string dir = argv[1];
    int level = std::stoi(argv[2]), workers = std::stoi(argv[3]);
    if (level < 0 || level > 13 || workers < 1 || workers > 128)
      throw std::runtime_error("Invalid census domain");
    U64 n = 20ull << (2 * level);
    std::string stem = dir + "/L" + std::to_string(level);
    auto layout = std::make_unique<Layout>(dir);
    FileMap in(stem + ".internal", n * 9, false),
        in2(stem + ".internal2", n * 7, false);
    FileMap ex(stem + ".external", n * 3, false),
        ex2(stem + ".external2", n * 3, false),
        gates(stem + ".gates", n * 3, false);
    std::atomic<U64> cursor{0};
    std::vector<Counts> pieces(workers);
    std::vector<std::thread> pool;
    for (int w = 0; w < workers; ++w)
      pool.emplace_back([&, w] {
        auto &out = pieces[w];
        for (;;) {
          U64 start = cursor.fetch_add(32768);
          if (start >= n)
            break;
          for (U64 c = start; c < std::min(n, start + 32768); ++c) {
            unsigned word = load_le(in.data + 9 * c, 2);
            U32 first = both(in.data + 9 * c + 6),
                second = both(in2.data + 7 * c + 4);
            unsigned shape = layout->shape[word];
            for (unsigned p = 0; p < 12; ++p) {
              auto v = out.sites[layout->role[word][p]];
              v[0]++;
              v[1] += (first >> p) & 1;
              v[2] += (second >> p) & 1;
              v[3] += ((first & second) >> p) & 1;
            }
            for (unsigned d = 0; d < 4; ++d) {
              auto counts = layout->pair_count[first][d];
              out.lag[shape][d] +=
                  counts[0][second & 63] + counts[1][second >> 6];
            }
            auto tile = c >> (2 * std::max(0, level - 3));
            auto region = out.sky[tile];
            region[0]++;
            region[1] += __builtin_popcount(word) == 1;
            region[2] += __builtin_popcount(first);
            region[3] += __builtin_popcount(second);
            for (unsigned j = 0; j < 3; ++j) {
              auto g = peer(*layout, level, U32(c), j);
              auto code = gates.data[3 * c + j];
              unsigned p = code & 15, q = code >> 4;
              U64 other = g.cell;
              unsigned unlike =
                  ((word >> p) ^ (load_le(in.data + 9 * other, 2) >> q)) & 1;
              unsigned neighbor1 = (both(in.data + 9 * other + 6) >> q) & 1,
                       neighbor2 = (both(in2.data + 7 * other + 4) >> q) & 1;
              unsigned late1 = (ex.data[3 * c + j] >> 6) == 3,
                       late2 = (ex2.data[3 * c + j] >> 6) == 3;
              out.gateways[shape][0][8 * unlike + 4 * neighbor1 +
                                     2 * ((first >> p) & 1) + late1]++;
              out.gateways[shape][1][8 * unlike + 4 * neighbor2 +
                                     2 * ((second >> p) & 1) + late2]++;
              auto group =
                  out.gateway_types[tile][2 * (12 * p + q) + (c > other)];
              group[0]++;
              group[1] += late2;
              region[4] += late1;
              region[5] += late2;
            }
          }
        }
      });
    for (auto &thread : pool)
      thread.join();
    auto total = std::make_unique<Counts>();
    auto &all = *total;
    for (auto &result : pieces)
      all.add(result);
    std::ofstream out(stem + ".patterns.bin", std::ios::binary);
    auto write = [&](const auto &x) {
      out.write(reinterpret_cast<const char *>(&x), sizeof(x));
    };
    write(all.sites);
    write(all.lag);
    write(all.gateways);
    write(all.sky);
    write(all.gateway_types);
    if (!out)
      throw std::runtime_error("Could not save pattern census");
    return 0;
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
