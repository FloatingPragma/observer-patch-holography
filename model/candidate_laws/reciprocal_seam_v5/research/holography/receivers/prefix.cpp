// Complete prefixes from reported appointments and the reporting cut.
// No supplied journal membership, stops, versions or incoming slots.
#include "panel.hpp"
#pragma pack(push, 1)
struct Home {
  U name;
  uint8_t core, load;
};
struct Record {
  L name;
  U count;
  uint8_t load, slot;
};
#pragma pack(pop)
static_assert(sizeof(Home) == 6 && sizeof(Record) == 14);
using Depth = uint16_t;
constexpr Depth far = std::numeric_limits<Depth>::max();

struct Services {
  U n;
  Input<Home> home;
  std::vector<Edge> link;
  std::vector<Depth> radius;
  std::vector<uint8_t> flags;
  U stop = 0;
  Services(U count, const std::string &path)
      : n(count), home(path + "/prefix.bin", n), link(n), radius(n, far),
        flags(n, 0) {
    Input<Edge> peer(path + "/neighbors.u32", n);
    Input<Flux> meter(path + "/electric.i8", n);
    for (U i = 0; i < n; ++i) {
      if (!home[i].core)
        continue;
      for (U s = 0; s < 3; ++s) {
        int f = meter[i][s];
        U y = peer[i][s];
        require(y < n && i != y, "invalid contact");
        U t = 0;
        while (t < 3 && peer[y][t] != i)
          ++t;
        require(t < 3 && meter[y][t] == (f == -128 ? -128 : -f),
                "two ends disagree");
        link[i][s] = (f == -128 ? none : y);
      }
    }
  }
  // Minimum radius about C containing a path realizing both outputs.
  void prefix(U root, U j) {
    require(root < n && home[root].core, "unknown root");
    std::vector<Depth> d(n, far), need(n, far);
    std::vector<uint8_t> slot(n, 3);
    std::vector<U> current{root}, next;
    d[root] = 0;
    need[root] = (j ? radius[root] : 0);
    U cut = none;
    for (U h = 1; !current.empty() && (!j || h < cut); ++h) {
      require(h < far, "depth overflow");
      next.clear();
      for (U x : current) {
        for (U s = 0; s < 3; ++s) {
          U y = link[x][s];
          if (y == none || d[y] < h)
            continue;
          if (!home[y].core) {
            cut = std::min(cut, h);
            continue;
          }
          if (d[y] == far) {
            next.push_back(y);
            d[y] = h;
          }
          uint8_t first = x == root ? uint8_t(s) : slot[x];
          Depth cost = (j ? std::max(need[x], radius[y]) : Depth(h));
          if (first < slot[y] || (first == slot[y] && cost < need[y])) {
            slot[y] = first;
            need[y] = cost;
          }
        }
      }
      current.swap(next);
    }
    require(cut != none, "cut never encountered");
    if (!j) {
      radius = d;
      stop = cut - 1;
    }
    U count = 0, depth = 0, over = 0, miss = 0, furthest = 0, req = 0;
    for (U i = 0; i < n; ++i)
      if (d[i] < cut) {
        require(need[i] != far && need[i] >= radius[i] &&
                    (i == root || slot[i] < 3),
                "bad path");
        ++count;
        flags[i] |= uint8_t(1 << j);
        depth = std::max<U>(depth, d[i]);
        over += radius[i] > stop;
        miss += need[i] > stop;
        furthest = std::max<U>(furthest, radius[i]);
        req = std::max<U>(req, need[i]);
      }
    std::array<U, 8> head{home[root].name, count, depth, cut, over, miss,
                          furthest,        req};
    std::cout.write(reinterpret_cast<const char *>(head.data()), sizeof(head));
    std::vector<Record> rows;
    rows.reserve(1 << 17);
    auto flush = [&]() {
      std::cout.write(reinterpret_cast<const char *>(rows.data()),
                      rows.size() * sizeof(Record));
      rows.clear();
    };
    for (U i = 0; i < n; ++i)
      if (d[i] < cut) {
        rows.push_back({home[i].name, d[i], home[i].load, slot[i]});
        if (rows.size() == (1 << 17))
          flush();
      }
    flush();
    std::cerr << "receiver " << home[root].name << " count " << count
              << " last " << depth << " beyond C " << over << " routes " << miss
              << " require " << req << "\n";
  }
  void finish() {
    std::array<U, 128> subsets{};
    for (auto x : flags)
      ++subsets[x];
    std::cout.write(reinterpret_cast<const char *>(subsets.data()),
                    sizeof(subsets));
    for (U i = 0; i < n; ++i)
      if (flags[i] == 127)
        std::cout.write(reinterpret_cast<const char *>(&home[i].name),
                        sizeof(U));
  }
};
int main(int argc, char **argv) try {
  require(argc == 10, "prefix directory total r0 ... r6");
  std::ios::sync_with_stdio(false);
  Services s(std::stoul(argv[2]), argv[1]);
  for (U j = 0; j < 7; ++j)
    s.prefix(std::stoul(argv[3 + j]), j);
  s.finish();
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << "\n";
  return 1;
}
