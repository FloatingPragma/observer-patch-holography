#include "records.hpp"

using Vector = std::array<double, 3>;
Vector apply_turn(const double matrix[3][3], const Vector &u) {
  return {dot(matrix[0], u.data()), dot(matrix[1], u.data()),
          dot(matrix[2], u.data())};
}

struct Sphere {
  const Tables &t;
  unsigned level;
  U64 seed;
  const byte *gates, *first_internal, *first_external;
  const byte *second_internal = nullptr;

  unsigned sector(U32 c, unsigned p) const {
    return (load_le(first_internal + 9ull * c, 2) >> p) & 1;
  }

  Vector first_internal_vector(U32 c, unsigned p, unsigned s) const {
    U32 signs = load_le(first_internal + 9ull * c + 2, 4);
    auto u = t.state[p][s][history(t, p, signs)];
    return {u[0], u[1], u[2]};
  }

  Vector after_first_gateway(U32 c, unsigned j, unsigned p, unsigned s,
                             bool lower, const Vector &u) const {
    unsigned q = gates[3ull * c + j] >> 4;
    unsigned k = __builtin_popcount(first_external[3ull * c + j] & 15);
    return apply_turn(lower ? t.turns[p][q][s][k] : t.turns[q][p][s][k], u);
  }

  void inside(U32 c, byte *r) const {
    unsigned w = load_le(first_internal + 9ull * c, 2);
    Vector v[12];
    for (unsigned p = 0; p < 12; ++p)
      v[p] = first_internal_vector(c, p, (w >> p) & 1);
    for (unsigned j = 0; j < 3; ++j) {
      unsigned p = gates[3ull * c + j] & 15;
      v[p] = after_first_gateway(c, j, p, (w >> p) & 1,
                                 c < peer(t, level, c, j).cell, v[p]);
    }
    U32 signs = 0, meters = 0;
    for (int i = 29; i >= 0; --i) {
      auto p = t.edges[i][0], q = t.edges[i][1];
      unsigned s = (w >> p) & 1, other = (w >> q) & 1;
      double y = s == other ? dot(v[p].data(), v[q].data()) : 0.;
      if (draw(seed, c, 192 + i, cutoff((1. - y * y) / 2))) {
        signs |= 1u << i;
        v[p] = apply_turn(t.turns[p][q][s][1], v[p]);
        v[q] = apply_turn(t.turns[p][q][other][1], v[q]);
      }
    }
    for (unsigned p = 0; p < 12; ++p) {
      U64 cut = cutoff(1. - v[p][0] * v[p][0]);
      meters |= U32(draw(seed, c, 224 + p, cut)) << p;
      meters |= U32(draw(seed, c, 240 + p, cut)) << (12 + p);
    }
    store_le(r, 4, signs);
    store_le(r + 4, 3, meters);
  }

  Vector at_second_gateway(U32 c, unsigned j, unsigned p, unsigned s,
                           bool lower) const {
    Vector u =
        after_first_gateway(c, j, p, s, lower, first_internal_vector(c, p, s));
    U32 signs = load_le(second_internal + 7ull * c, 4);
    for (int k = 4; k >= 0; --k) {
      unsigned i = t.incident[p][k];
      if ((signs >> i) & 1) {
        unsigned a = t.edges[i][0], b = t.edges[i][1];
        u = apply_turn(t.turns[a][b][s][1], u);
      }
    }
    return u;
  }

  void outside(U32 c, byte *r) const {
    for (unsigned j = 0; j < 3; ++j) {
      auto g = peer(t, level, c, j);
      bool lower = c < g.cell;
      unsigned code = gates[3ull * c + j], p = code & 15, q = code >> 4;
      unsigned s = sector(c, p), other = sector(g.cell, q);
      Vector u = at_second_gateway(c, j, p, s, lower);
      double overlap = 0;
      if (s == other) {
        Vector v = at_second_gateway(g.cell, g.slot, q, other, !lower);
        overlap = dot(u.data(), v.data());
      }
      U64 cut = cutoff((1. - overlap * overlap) / 2.);
      const auto turns = lower ? t.turns[p][q][s] : t.turns[q][p][s];
      unsigned n = 0, record = 0;
      for (unsigned visit = 0; visit < 4; ++visit) {
        if (draw(seed, lower ? c : g.cell,
                 272 + 4 * (lower ? j : g.slot) + visit, cut)) {
          record |= 1u << visit;
          ++n;
        }
        if (visit == 0 || visit == 3) {
          double x = dot(turns[n][0], u.data());
          U64 threshold = cutoff(1. - x * x);
          unsigned offset = visit == 0 ? 0 : 2;
          unsigned tag = 304 + 4 * j + offset;
          record |= unsigned(draw(seed, c, tag, threshold)) << (4 + offset);
          record |= unsigned(draw(seed, c, tag + 1, threshold)) << (5 + offset);
        }
      }
      r[j] = byte(record);
    }
  }
};

int main(int argc, char **argv) {
  try {
    if (argc != 5)
      throw std::runtime_error(
          "usage: follow folder level internal2|external2 workers");
    std::string folder = argv[1], phase = argv[3];
    int level = std::stoi(argv[2]), workers = std::stoi(argv[4]);
    if (level < 0 || level > 13 || workers < 1 || workers > 128 ||
        (phase != "internal2" && phase != "external2"))
      throw std::runtime_error("Invalid execution domain");
    U64 n = 20ull << (2 * level);
    std::string prefix = folder + "/L" + std::to_string(level);
    auto t = std::make_unique<Tables>(folder + "/tables.bin");
    FileMap gates(prefix + ".gates", 3 * n, false),
        inner(prefix + ".internal", 9 * n, false),
        ext(prefix + ".external", 3 * n, false);
    Sphere sphere{*t,         unsigned(level), 2026112900ull + level,
                  gates.data, inner.data,      ext.data};
    bool inside = phase == "internal2";
    std::unique_ptr<FileMap> second;
    if (!inside) {
      second = std::make_unique<FileMap>(prefix + ".internal2", 7 * n, false);
      sphere.second_internal = second->data;
    }
    FileMap output(prefix + "." + phase + ".tmp", (inside ? 7 : 3) * n, true);
    std::atomic<U64> cursor{0};
    std::vector<std::thread> threads;
    for (int w = 0; w < workers; ++w)
      threads.emplace_back([&] {
        for (;;) {
          U64 a = cursor.fetch_add(32768);
          if (a >= n)
            break;
          for (U64 c = a; c < std::min(n, a + 32768); ++c) {
            if (inside)
              sphere.inside(U32(c), output.data + 7 * c);
            else
              sphere.outside(U32(c), output.data + 3 * c);
          }
        }
      });
    for (auto &w : threads)
      w.join();
    output.flush();
    auto final = prefix + "." + phase;
    if (link((final + ".tmp").c_str(), final.c_str()) ||
        unlink((final + ".tmp").c_str()))
      throw std::runtime_error("Publishing completed pass");
    std::cout << "L" << level << " " << phase << " " << n << " complete\n";
    return 0;
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
