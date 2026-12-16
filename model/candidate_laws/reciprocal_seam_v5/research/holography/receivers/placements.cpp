// Sharp odd placements from the next load at either endpoint.
// The terminal load opens a second test where both sides have stopped.
#include "decisions.hpp"
#pragma pack(push, 1)
struct Prediction {
  U lo, hi;
  uint8_t count, bit;
};
#pragma pack(pop)
static_assert(sizeof(Prediction) == 10);

U next_load(const Offers &o, U s) {
  U next = none;
  for (U t = 0; t < 3; ++t)
    if (o.rank(t) > o.rank(s) && (next == none || o.rank(t) < o.rank(next)))
      next = t;
  return next == none ? none : o.loads[next] & 3;
}
int main(int argc, char **argv) try {
  require(argc == 6, "placements ROWS DIR SHARED TOTAL OUTPUT");
  const std::string dir(argv[2]);
  U n = std::stoul(argv[3]), total = std::stoul(argv[4]);
  Input<Report> rows(argv[1], n);
  Input<U> index(dir + "/index.i32", total);
  Input<Edge> peer(dir + "/neighbors.u32", total);
  Input<Offers> tape(dir + "/offers.bin", n);
  std::ofstream out(argv[5], std::ios::binary);
  U internal = 0, exits = 0, equal = 0, strict = 0, wrong = 0, invalid = 0,
    totals[3][2]{}, via[3]{};
  for (U x = 0; x < total; ++x) {
    U a = index[x];
    if (a == none)
      continue;
    const auto &lo = tape[a];
    require(a < n, "index");
    for (U s = 0; s < 3; ++s) {
      if (!lo.rank(s))
        continue;
      U y = peer[x][s];
      require(y < total && y != x, "peer");
      U b = index[y];
      if (b == none) {
        ++exits;
        continue;
      }
      if (b < a)
        continue;
      require(b < n && rows[a].name < rows[b].name, "order");
      ++internal;
      const auto &hi = tape[b];
      U t = 0;
      while (t < 3 && peer[y][t] != x)
        ++t;
      U l = lo.loads[s] & 3, r = lo.loads[s] >> 2;
      require(t < 3 && hi.rank(t) == lo.rank(s) && l < 3 && r < 3 &&
                  hi.loads[t] == (4 * l + r),
              "paired report");
      if (l == r) {
        ++equal;
        continue;
      }
      if ((l + r) % 2 == 0) {
        ++strict;
        continue;
      }
      U left = next_load(lo, s), right = next_load(hi, t);
      U count = (left != none) + (right != none);
      if (count == 2)
        require(left + right == l + r, "disagreeing later reports");
      U answer = none;
      if (count) {
        if (left != none) {
          answer = left;
          ++via[0];
        } else {
          answer = l + r - right;
          ++via[1];
        }
        // Substitute terminal stock at the reader that supplied the prediction.
        U alt = left != none ? lo.terminal : l + r - hi.terminal;
        if (alt != l && alt != r)
          ++invalid;
        else if (answer != alt)
          ++wrong;
      } else {
        // Only in this separate branch do we unseal a terminal for a
        // prediction.
        answer = lo.terminal;
        require(answer + hi.terminal == l + r, "inconsistent last contact");
        ++via[2];
      }
      require(answer == l || answer == r, "invalid output");
      ++totals[count][answer != l];
      Prediction record{rows[a].name, rows[b].name, uint8_t(count),
                        uint8_t(answer - (l + r) / 2)};
      out.write(reinterpret_cast<const char *>(&record), sizeof(record));
    }
  }
  out.close();
  require(bool(out), "write");
  std::cout << "{\"internal\":" << internal << ",\"exits\":" << exits
            << ",\"equal\":" << equal << ",\"strict\":" << strict
            << ",\"wrong\":" << wrong << ",\"impossible\":" << invalid
            << ",\"read_lo\":" << via[0] << ",\"read_hi\":" << via[1]
            << ",\"supplement\":" << via[2] << ",\"by_successors\":[";
  for (U i = 0; i < 3; ++i)
    std::cout << (i ? ",[" : "[") << totals[i][0] << "," << totals[i][1] << "]";
  std::cout << "]}\n";
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << "\n";
  return 1;
}
