#include "panel.hpp"

struct Panel {
  U n;
  std::vector<Edge> near;
  std::vector<U> rim, base;
  Panel(U size, U all, const std::string &folder, const Input<Report> &reports)
      : n(size), near(size), base(size) {
    Input<U> index(folder + "/index.i32", all);
    Input<Edge> target(folder + "/neighbors.u32", all);
    Input<Flux> meter(folder + "/electric.i8", all);
    U next = 0;
    L internal = 0, external = 0;
    for (U i = 0; i < all; ++i) {
      U k = index[i];
      if (k == none)
        continue;
      require(k == next++ && k < n, "shared row index");
      U tag = reports[k].marks & 3;
      require(tag < 3, "home load");
      bool on_rim = false;
      for (U s = 0; s < 3; ++s) {
        U j = target[i][s];
        int f = meter[i][s];
        tag *= 41;
        near[k][s] = none;
        if (f == -128)
          continue;
        require(-4 <= f && f <= 4 && j < all && j != i, "electric reading");
        U t = 0;
        while (t < 3 && target[j][t] != i)
          ++t;
        require(t < 3 && meter[j][t] == -f,
                "reverse slot and electric reading");
        U peer = index[j];
        if (peer == none) {
          on_rim = true;
          near[k][s] = exit_gate;
          t = 3;
          ++external;
        } else {
          require(peer < n, "peer offset");
          near[k][s] = peer;
          ++internal;
        }
        tag += 1 + 4 * (f + 4) + t;
      }
      if (on_rim)
        rim.push_back(k);
      base[k] = tag;
    }
    require(next == n && (internal & 1) == 0, "coverage");
    std::cout << "{\"rows\":" << n << ",\"interface\":" << rim.size()
              << ",\"inner_edges\":" << internal / 2
              << ",\"open_slots\":" << external << ",\n";
    std::cerr << "interface " << rim.size() << " open slots " << external
              << '\n';
  }
};

void forecast(const Panel &u, const Input<Report> &r, U root, unsigned j,
              bool boundary) {
  std::vector<U> d(u.n, none), front, next;
  std::vector<U> seed;
  std::vector<uint8_t> first_hop(u.n, 3);
  d[root] = 0;
  if (boundary) {
    seed = u.rim;
    std::sort(seed.begin(), seed.end(),
              [&](U x, U y) { return r[x].version(j) < r[y].version(j); });
    for (U x : seed) {
      d[x] = U(r[x].version(j));
      first_hop[x] = r[x].port(j);
    }
  }
  size_t cursor = 0;
  front.push_back(root);
  for (U step = 0; !front.empty() || cursor < seed.size(); ++step) {
    while (cursor < seed.size() && U(r[seed[cursor]].version(j)) == step) {
      U x = seed[cursor++];
      if (x != root)
        front.push_back(x);
    }
    next.clear();
    for (U x : front) {
      require(d[x] == step, "ordered local continuation");
      for (U s = 0; s < 3; ++s) {
        U y = u.near[x][s];
        if (y >= u.n || d[y] < step + 1)
          continue;
        uint8_t inherited = x == root ? uint8_t(s) : first_hop[x];
        if (d[y] > step + 1) {
          d[y] = step + 1;
          next.push_back(y);
          first_hop[y] = inherited;
        } else
          first_hop[y] = std::min(first_hop[y], inherited);
      }
    }
    next.swap(front);
  }
  L away = 0, wrong = 0, miss_port = 0, bad_inner = 0, need = 0,
    forced_slot = 0;
  U largest = 0, first = none;
  for (U x = 0; x < u.n; ++x) {
    bool rim = false;
    int port = first_hop[x], inside = 3;
    U real = U(r[x].version(j));
    for (int s = 0; s < 3; ++s) {
      U y = u.near[x][s];
      if (y == exit_gate)
        rim = true;
      if (y >= u.n)
        continue;
      if (U(r[y].version(j)) + 1 == real) {
        int inherited = r[y].port(j);
        if (y == root) {
          inherited = 0;
          while (inherited < 3 && u.near[y][inherited] != x)
            ++inherited;
          require(inherited < 3, "root return slot");
        }
        inside = std::min(inside, inherited);
      }
    }
    if (x != root && inside == 3) {
      ++need;
      require(rim, "a report needs an earlier supplier");
    }
    if (inside != r[x].port(j)) {
      ++forced_slot;
      require(rim && r[x].port(j) < inside, "external supplier");
    }
    if (d[x] == none)
      ++away;
    else {
      require(d[x] >= real, "shorter than journal");
      largest = std::max(largest, d[x] - real);
    }
    bool version_fail = d[x] != real;
    bool slot_fail = port != r[x].port(j);
    if (version_fail || slot_fail) {
      if (!rim)
        ++bad_inner;
      if (first == none)
        first = r[x].name;
    }
    wrong += version_fail;
    miss_port += slot_fail;
  }
  if (boundary)
    require(!wrong && !miss_port && !away, "interior reconstruction failed");
  std::cout << "{\"boundary\":" << (boundary ? "true" : "false")
            << ",\"version_errors\":" << wrong
            << ",\"port_errors\":" << miss_port
            << ",\"interior_either\":" << bad_inner
            << ",\"unreachable\":" << away
            << ",\"max_finite_delay\":" << largest
            << ",\"first_error\":" << (first == none ? -1 : int64_t(first))
            << ",\"positive_minima\":" << need
            << ",\"outside_supplied_first\":" << forced_slot << "}";
  std::cerr << "receiver " << r[root].name << " boundary " << boundary
            << " errors " << wrong << "," << miss_port << '\n';
}

L mix(L x) {
  x ^= x >> 30;
  x *= UINT64_C(0xbf58476d1ce4e5b9);
  x ^= x >> 27;
  x *= UINT64_C(0x94d049bb133111eb);
  return x ^ (x >> 31);
}
void isolate(const Panel &u, const Input<Report> &r) {
  std::vector<U> labels = u.base, updated(u.n), active(u.n), size(u.n);
  std::vector<U> distinct(3 * 41 * 41 * 41, 0);
  for (U i = 0; i < u.n; ++i) {
    ++distinct[labels[i]];
    active[i] = i;
  }
  U count = 0, single = 0, big = 0;
  for (auto a : distinct) {
    count += a > 0;
    single += a == 1;
    big = std::max(big, a);
  }
  std::cout << ",\"anonymous\":[[" << count << ',' << single << ',' << big
            << "]";
  std::cerr << "anonymous " << count << " unique " << single << " max " << big
            << '\n';
  U depth = 0;
  if (count == u.n)
    active.clear(); // No residual pairs when the opening reports already separate.
  // Every result class is keyed by an exact comparison, never by hash equality.
  // On the first round include every item, so subsequent labels are disjoint
  // row offsets.
  while (active.size() && count < u.n) {
    size_t cap = 32;
    while (cap < active.size() * 3 / 2)
      cap *= 2;
    std::vector<U> slots(cap, none);
    auto word = [&](U x) {
      std::array<U, 4> a{labels[x], 0, 0, 0};
      for (U s = 0; s < 3; ++s) {
        U y = u.near[x][s];
        a[1 + s] = (y < u.n ? labels[y] : y);
      }
      return a;
    };
    for (U x : active)
      size[x] = 0;
    for (U x : active) {
      auto a = word(x);
      L hash = mix(mix(L(a[0]) << 32 | a[1]) ^ (L(a[2]) << 32 | a[3]));
      U slot = hash & (cap - 1);
      while (slots[slot] != none && word(slots[slot]) != a)
        slot = (slot + 1) & (cap - 1);
      if (slots[slot] == none)
        slots[slot] = x;
      updated[x] = slots[slot];
      ++size[updated[x]];
    }
    ++depth;
    U distinct_count = u.n - U(active.size()), keep = 0;
    big = 1;
    for (U x : active) {
      labels[x] = updated[x];
      distinct_count += labels[x] == x;
      U len = size[labels[x]];
      big = std::max(big, len);
      if (len > 1)
        active[keep++] = x;
    }
    active.resize(keep);
    single = u.n - keep;
    std::cerr << "depth " << depth << " anonymous " << distinct_count
              << " unique " << single << " max " << big << '\n';
    std::cout << ",[" << distinct_count << ',' << single << ',' << big << "]";
    if (distinct_count == count)
      break;
    count = distinct_count;
  }
  std::cout << "],\"residual_sample\":[";
  for (size_t i = 0; i < std::min<size_t>(active.size(), 12); ++i) {
    U x = active[i];
    if (i)
      std::cout << ',';
    std::cout << "[" << r[x].name << ',' << r[labels[x]].name << "]";
  }
  std::cout << "]";
}

int main(int argc, char **argv) try {
  require(argc == 13, "surface ROWS DIRECTORY SIZE ALL MODE ROOT0 ... ROOT6");
  U n = std::stoul(argv[3]), total = std::stoul(argv[4]);
  Input<Report> report(argv[1], n);
  Panel panel(n, total, argv[2], report);
  std::cout << "\"panels\":[";
  for (unsigned j = 0; j < 7; ++j) {
    U root = std::stoul(argv[6 + j]);
    require(root < n && report[root].version(j) == 0, "receiver");
    if (j)
      std::cout << ',';
    std::cout << "[";
    for (unsigned k = 0; k < 2; ++k) {
      if (k)
        std::cout << ',';
      forecast(panel, report, root, j, k);
    }
    std::cout << "]" << std::flush;
  }
  std::cout << "]";
  if (std::string(argv[5]) == "all")
    isolate(panel, report);
  std::cout << "}\n";
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << '\n';
  return 1;
}
