// A lower bound on distinguishable public load reports, conditional on all
// opening journals. No contact outcome is used in selecting the observers.
#include "decisions.hpp"
#include <memory>
int main(int argc, char **argv) try {
  require(argc == 5 || argc == 6, "loads ROWS DIRECTORY SHARED TOTAL [OUTPUT]");
  const std::string dir(argv[2]);
  U n = std::stoul(argv[3]), total = std::stoul(argv[4]);
  Input<Report> rows(argv[1], n);
  Input<U> index(dir + "/index.i32", total);
  Input<Edge> peer(dir + "/neighbors.u32", total);
  Input<Flux> meter(dir + "/electric.i8", total);
  std::unique_ptr<Detector> detector;
  if (argc == 6)
    detector = std::make_unique<Detector>(dir, n, argv[5]);
  std::vector<uint8_t> used(n, 0);
  U candidates = 0, accepted = 0, by[3][4]{}, joined = 0;
  // Disjoint sets of initial single peers, including all service partners of
  // those peers in the domain. A shared second neighbour is harmless.
  for (U w = 0; w < total; ++w) {
    U k = index[w];
    if (k == none)
      continue;
    require(k == joined++ && k < n, "order");
    U x = rows[k].marks & 3;
    require(x <= 2, "load");
    if (x == 1)
      continue;
    Edge single{};
    U degree = 0;
    bool candidate = true, free = true;
    for (U s = 0; s < 3 && candidate; ++s) {
      if (meter[w][s] == -128)
        continue;
      U p = peer[w][s];
      require(p < total && p != w, "invalid edge");
      U r = index[p];
      if (r == none || r >= n || (rows[r].marks & 3) != 1) {
        candidate = false;
        break;
      }
      bool back = false;
      for (U t = 0; t < 3; ++t) {
        if (meter[p][t] == -128)
          continue;
        U y = peer[p][t];
        require(y < total, "invalid peer");
        if (index[y] == none)
          candidate = false;
        if (y == w)
          back = true;
      }
      require(back, "service without reverse");
      if (used[r])
        free = false;
      for (U i = 0; i < degree; ++i)
        require(single[i] != r, "duplicate");
      single[degree++] = r;
    }
    if (!candidate || degree < 2)
      continue;
    ++candidates;
    if (!free)
      continue;
    ++accepted;
    if (detector)
      detector->read(w, rows, index, peer, meter);
    ++by[x][degree];
    for (U j = 0; j < degree; ++j)
      used[single[j]] = 1;
  }
  require(joined == n, "missing members");
  U singles = 0;
  for (auto x : used)
    singles += x;
  require(singles == 2 * (by[0][2] + by[2][2]) + 3 * (by[0][3] + by[2][3]),
          "disjointness");
  std::cout << "{\"eligible\":" << candidates << ",\"selected\":" << accepted
            << ",\"peers\":" << singles << ",\"vacancy\":[" << by[0][2] << ","
            << by[0][3] << "],\"double\":[" << by[2][2] << "," << by[2][3]
            << "]}\n";
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << "\n";
  return 1;
}
