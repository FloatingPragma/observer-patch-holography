#pragma once
#include "panel.hpp"

// Terminal stock is a deliberately separate substitution control.
struct Offers {
  uint8_t loads[3], order[6], terminal;
  unsigned rank(U s) const { return order[2 * s] + 256U * order[2 * s + 1]; }
  U following(unsigned previous) const {
    U answer = none;
    for (U s = 0; s < 3; ++s)
      if (rank(s) > previous && (answer == none || rank(s) < rank(answer)))
        answer = s;
    require(answer != none, "missing later comparison");
    return answer;
  }
};

struct Placement {
  U center, peer, other;
  uint8_t partner_load, after, at_center, terminal;
};
static_assert(sizeof(Offers) == 10 && sizeof(Placement) == 16);
struct Detector {
  Input<Offers> tape;
  std::vector<uint8_t> seen;
  std::ofstream out;
  Detector(const std::string &dir, U n, const char *dest)
      : tape(dir + "/offers.bin", n), seen(n), out(dest, std::ios::binary) {
    require(bool(out), "decision stream");
  }
  void read(U w, const Input<Report> &rows, const Input<U> &index,
            const Input<Edge> &peer, const Input<Flux> &meter) {
    auto check = [&](U x) {
      U k = index[x];
      for (U s = 0; s < 3; ++s) {
        U rank = tape[k].rank(s);
        require((rank > 0) == (meter[x][s] != -128), "service");
        if (rank)
          for (U u = 0; u < s; ++u)
            require(tape[k].rank(u) != rank, "duplicate rank");
      }
      U first = tape[k].following(0);
      require((tape[k].loads[first] & 3) == (rows[k].marks & 3),
              "opening load");
    };
    check(w);
    U a = index[w], first = tape[a].following(0);
    U p = peer[w][first], b = index[p];
    check(p);
    U stop = tape[a].rank(first);
    U s = tape[b].following(0);
    while (true) {
      U stamp = tape[b].rank(s);
      require(stamp <= stop && (stamp == stop) == (peer[p][s] == w),
              "first encounter");
      U mine = tape[b].loads[s] & 3, other = tape[b].loads[s] >> 2;
      require(mine == 1 && other < 3, "before first odd encounter");
      if (other != 1)
        break;
      s = tape[b].following(stamp);
    }
    U q = peer[p][s], c = index[q], t = 0;
    while (t < 3 && peer[q][t] != p)
      ++t;
    uint8_t other = tape[b].loads[s] >> 2;
    require(t < 3 && tape[c].loads[t] == (other | 4) &&
                tape[c].rank(t) == tape[b].rank(s),
            "reciprocal inputs");
    require(!(seen[b] & (1 << s)) && !(seen[c] & (1 << t)), "repeated tie");
    seen[b] |= 1 << s;
    seen[c] |= 1 << t;
    U reader = (q == w ? a : b);
    U next = tape[reader].following(tape[b].rank(s));
    uint8_t val = tape[reader].loads[next] & 3;
    require(val == 1 || val == other, "inadmissible next load");
    Placement result{rows[a].name, rows[b].name,    rows[c].name,         other,
                     val,          uint8_t(q == w), tape[reader].terminal};
    out.write(reinterpret_cast<const char *>(&result), sizeof(result));
    require(bool(out), "placement write");
  }
};
