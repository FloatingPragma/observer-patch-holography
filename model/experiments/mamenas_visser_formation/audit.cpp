#include "records.hpp"

unsigned ones(unsigned x) { return __builtin_popcount(x); }
struct Counts {
  std::array<U64, 4096> words{};
  // [A, B, A and B]; internal, first external read, fourth external read.
  U64 meters[3][3]{}, singleton_meters[3]{}, repeated_both = 0;
  U64 internal_both_across_sweeps = 0, gateway_both_across_sweeps = 0;
  U64 unlike = 0, internal_negative[2]{}, ext_hist[2][5]{},
      edges_two_singletons = 0;
  void add(const Counts &r) {
    for (unsigned i = 0; i < 4096; ++i)
      words[i] += r.words[i];
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j)
        meters[i][j] += r.meters[i][j];
      singleton_meters[i] += r.singleton_meters[i];
    }
    for (int i = 0; i < 2; ++i) {
      internal_negative[i] += r.internal_negative[i];
      for (int j = 0; j < 5; ++j)
        ext_hist[i][j] += r.ext_hist[i][j];
    }
    unlike += r.unlike;
    edges_two_singletons += r.edges_two_singletons;
    repeated_both += r.repeated_both;
    internal_both_across_sweeps += r.internal_both_across_sweeps;
    gateway_both_across_sweeps += r.gateway_both_across_sweeps;
  }
};
template <class T> void array(std::ostream &f, const T &numbers) {
  bool first = true;
  f << "[";
  for (auto n : numbers) {
    if (!first)
      f << ",";
    f << n;
    first = false;
  }
  f << "]";
}
void meter(U64 (&out)[3], unsigned a, unsigned b) {
  out[0] += ones(a);
  out[1] += ones(b);
  out[2] += ones(a & b);
}

int main(int argc, char **argv) {
  try {
    if (argc != 4 && argc != 5)
      throw std::runtime_error("usage: audit folder level workers [follow]");
    bool follow = argc == 5 && std::string(argv[4]) == "follow";
    if (argc == 5 && !follow)
      throw std::runtime_error("Unknown sweep");
    std::string folder = argv[1];
    int l = std::stoi(argv[2]), workers = std::stoi(argv[3]);
    if (l < 0 || l > 13 || workers < 1 || workers > 128)
      throw std::runtime_error("Invalid domain");
    const U64 n = 20ull << (2 * l);
    std::string prefix = folder + "/L" + std::to_string(l);
    auto t = std::make_unique<Tables>(folder + "/tables.bin");
    FileMap inner(prefix + ".internal", 9 * n, false),
        ext(prefix + ".external", 3 * n, false),
        gates(prefix + ".gates", 3 * n, false);
    std::unique_ptr<FileMap> later_inner, later_ext;
    if (follow) {
      later_inner =
          std::make_unique<FileMap>(prefix + ".internal2", 7 * n, false);
      later_ext =
          std::make_unique<FileMap>(prefix + ".external2", 3 * n, false);
    }
    const byte *external_records = follow ? later_ext->data : ext.data;
    std::array<U32, 4096> unlike_mask{};
    for (unsigned w = 0; w < 4096; ++w)
      for (unsigned i = 0; i < 30; ++i)
        unlike_mask[w] |= (((w >> t->edges[i][0]) ^ (w >> t->edges[i][1])) & 1)
                          << i;
    std::atomic<U64> cursor{0};
    std::atomic<bool> bad{false};
    std::vector<Counts> pieces(workers);
    std::vector<std::thread> threads;
    for (int id = 0; id < workers; ++id)
      threads.emplace_back([&, id] {
        Counts &out = pieces[id];
        for (;;) {
          U64 a = cursor.fetch_add(32768);
          if (a >= n || bad)
            break;
          for (U64 c = a; c < std::min(n, a + 32768); ++c) {
            const byte *r = inner.data + 9 * c;
            const byte *booking = follow ? later_inner->data + 7 * c : r + 2;
            U32 w = load_le(r, 2), signs = load_le(booking, 4),
                hits = load_le(booking + 4, 3), A = hits & 4095, B = hits >> 12;
            if (w >= 4096 || (signs >> 30) ||
                (!follow && (w == 0 || w == 4095) && (signs || hits))) {
              bad = true;
              break;
            }
            if (follow) {
              U32 initial = load_le(r + 6, 3);
              out.internal_both_across_sweeps +=
                  ones(initial & (initial >> 12) & A & B);
            }
            out.words[w]++;
            meter(out.meters[0], A, B);
            bool singleton = ones(w) == 1;
            if (singleton)
              meter(out.singleton_meters, A & w, B & w);
            U32 mask = unlike_mask[w];
            out.unlike += ones(mask);
            out.internal_negative[1] += ones(signs & mask);
            out.internal_negative[0] += ones(signs & ~mask);
            unsigned used = 0;
            for (unsigned j = 0; j < 3; ++j) {
              auto g = peer(*t, l, U32(c), j);
              byte pair = gates.data[3 * c + j],
                   records = external_records[3 * c + j];
              unsigned p = pair & 15, q = pair >> 4;
              if (p >= 12 || q >= 12 || (used & (1u << p)) || g.cell >= n ||
                  gates.data[size_t(g.cell) * 3 + g.slot] !=
                      byte((p << 4) | q) ||
                  ((external_records[size_t(g.cell) * 3 + g.slot] ^ records) &
                   15)) {
                bad = true;
                break;
              }
              used |= 1u << p;
              meter(out.meters[1], (records >> 4) & 1, (records >> 5) & 1);
              meter(out.meters[2], (records >> 6) & 1, records >> 7);
              out.repeated_both += ((A & B) >> p & 1) && (records >> 4) == 15;
              if (follow)
                out.gateway_both_across_sweeps +=
                    ((records & ext.data[3 * c + j]) >> 6) == 3;
              if (c < g.cell) {
                unsigned other = load_le(inner.data + size_t(g.cell) * 9, 2);
                unsigned different = ((w >> p) ^ (other >> q)) & 1;
                out.ext_hist[different][ones(records & 15)]++;
                out.edges_two_singletons += singleton && ones(other) == 1;
              }
            }
          }
        }
      });
    for (auto &th : threads)
      th.join();
    if (bad)
      throw std::runtime_error("Invalid or inconsistent observer histories");
    Counts all;
    for (auto &part : pieces)
      all.add(part);
    U64 edges = 0, cells = 0;
    for (auto num : all.words)
      cells += num;
    for (auto &group : all.ext_hist)
      for (auto num : group)
        edges += num;
    if (cells != n || edges != 3 * n / 2)
      throw std::runtime_error("Incomplete census");
    std::ofstream f(prefix + (follow ? ".audit2.json" : ".audit.json"));
    f << "{\n\"level\":" << l << ",\"cells\":" << n << ",\"ports\":" << 12 * n
      << ",\"external_seams\":" << edges;
    f << ",\n\"internal_unlike\":" << all.unlike
      << ",\"internal_AB_minus_same_opposite\":";
    array(f, all.internal_negative);
    f << ",\n\"meter_names\":[\"A\",\"B\",\"A_and_B\"],\"internal_meters\":";
    array(f, all.meters[0]);
    f << ",\"gateway_after_1\":";
    array(f, all.meters[1]);
    f << ",\"gateway_after_4\":";
    array(f, all.meters[2]);
    f << ",\"singleton_mark_internal_meters\":";
    array(f, all.singleton_meters);
    f << ",\"gateway_both_labs_all_three_cuts\":" << all.repeated_both;
    if (follow) {
      f << ",\"internal_both_labs_both_sweeps\":"
        << all.internal_both_across_sweeps;
      f << ",\"gateway_both_labs_both_sweep_ends\":"
        << all.gateway_both_across_sweeps;
    }
    f << ",\n\"external_AB_minus_histogram_same\":";
    array(f, all.ext_hist[0]);
    f << ",\"external_AB_minus_histogram_opposite\":";
    array(f, all.ext_hist[1]);
    f << ",\"edges_with_two_singleton_cells\":" << all.edges_two_singletons;
    f << ",\"inconsistent_peer_records\":0,\n\"labelled_word_counts\":";
    array(f, all.words);
    f << "\n}\n";
    if (!f)
      throw std::runtime_error("Writing census");
    return 0;
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
