// A second forecast. No exterior arrival, version, load, or first slot is an
// input.
#include "panel.hpp"
struct Belt {
  U n;
  std::vector<Edge> near;
  std::vector<uint8_t> height;
  std::vector<U> size;
  Belt(U count, U total, const std::string &path, U reach)
      : n(count), size(reach + 1) {
    Input<U> index(path + "/index.i32", total);
    Input<Edge> other(path + "/neighbors.u32", total);
    Input<Flux> meter(path + "/electric.i8", total);
    std::vector<U> ordered;
    std::vector<U> row(total, none);
    require(reach < 255, "belt width");
    const size_t hint = std::min<size_t>(total, n + 80000 * (reach + 1));
    near.reserve(hint);
    height.reserve(hint);
    ordered.reserve(hint);
    for (U x = 0; x < total; ++x)
      if (index[x] != none) {
        require(index[x] == ordered.size(), "registered membership");
        row[x] = index[x];
        ordered.push_back(x);
        height.push_back(0);
      }
    require(ordered.size() == n, "domain");
    size[0] = n;
    for (U k = 0; k < ordered.size(); ++k) {
      U x = ordered[k];
      unsigned h = height[k];
      Edge e{none, none, none};
      for (U s = 0; s < 3; ++s) {
        int f = meter[x][s];
        if (f == -128)
          continue;
        U y = other[x][s];
        require(y < total && x != y, "outside retained array");
        if (row[y] == none) {
          if (h == reach)
            continue;
          row[y] = ordered.size();
          ordered.push_back(y);
          height.push_back(h + 1);
          ++size[h + 1];
        }
        U t = 0;
        while (t < 3 && other[y][t] != x)
          ++t;
        require(t < 3 && meter[y][t] == -f, "contact mismatch");
        e[s] = row[y];
      }
      near.push_back(e);
    }
    std::cerr << "built " << near.size() << " homes from " << n << " at width "
              << reach << '\n';
  }
};
template <class T> void array_json(const std::vector<T> &a) {
  std::cout << '[';
  for (size_t j = 0; j < a.size(); ++j) {
    if (j)
      std::cout << ',';
    std::cout << a[j];
  }
  std::cout << ']';
}
void test(const Belt &g, U root, unsigned receiver,
          const Input<Report> &reference) {
  size_t n = g.near.size();
  std::vector<U> d(n, none), current{root}, next;
  std::vector<uint8_t> any(n, 255), tight(n, 255), slot(n, 3);
  d[root] = 0;
  any[root] = 0;
  tight[root] = 0;
  for (U round = 1; !current.empty(); ++round) {
    next.clear();
    for (U x : current) {
      for (U s = 0; s < 3; ++s) {
        U y = g.near[x][s];
        if (y == none || d[y] < round)
          continue;
        if (d[y] == none) {
          d[y] = round;
          next.push_back(y);
        }
        any[y] = std::min(any[y], std::max(any[x], g.height[y]));
        uint8_t pass = x == root ? uint8_t(s) : slot[x];
        uint8_t cost = std::max(tight[x], g.height[y]);
        if (pass < slot[y] || (pass == slot[y] && cost < tight[y])) {
          slot[y] = pass;
          tight[y] = cost;
        }
      }
    }
    current.swap(next);
  }
  // Only now compare with the held table. Heights count exterior steps to the
  // nearest member.
  std::vector<U> distances(g.size.size()), full(g.size.size());
  U dv = 0, dp = 0, largest = 0, witness = none;
  for (U k = 0; k < g.n; ++k) {
    require(d[k] != none && tight[k] < full.size() && any[k] <= tight[k],
            "unreachable");
    require(U(reference[k].version(receiver)) <= d[k],
            "underestimated global distance");
    dv += U(reference[k].version(receiver)) != d[k];
    dp += reference[k].port(receiver) != slot[k];
    ++distances[any[k]];
    ++full[tight[k]];
    if (tight[k] > largest) {
      largest = tight[k];
      witness = k;
    }
  }
  std::cerr << "receiver " << reference[root].name << " errors " << dv << ','
            << dp << " maximum " << largest << '\n';
  std::cout << "{\"versions\":" << dv << ",\"ports\":" << dp
            << ",\"required\":" << largest << ",\"witness\":"
            << (witness == none ? -1 : int64_t(reference[witness].name))
            << ",\"counts\":";
  array_json(distances);
  std::cout << ",\"both\":";
  array_json(full);
  std::cout << '}';
}
int main(int argc, char **argv) try {
  require(argc == 13, "collar ROWS DIRECTORY SIZE ALL WIDTH ROOT0 ... ROOT6");
  U n = std::stoul(argv[3]), total = std::stoul(argv[4]);
  U width = std::stoul(argv[5]);
  Belt belt(n, total, argv[2], width);
  Input<Report> reports(argv[1], n);
  std::cout << "{\"layers\":";
  array_json(belt.size);
  std::cout << ",\"panels\":[";
  for (U i = 0; i < 7; ++i) {
    if (i)
      std::cout << ',';
    test(belt, std::stoul(argv[6 + i]), i, reports);
  }
  std::cout << "]}\n";
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << '\n';
  return 1;
}
