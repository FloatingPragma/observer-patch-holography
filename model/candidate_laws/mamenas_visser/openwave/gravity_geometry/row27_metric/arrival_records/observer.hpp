#pragma once

#include <cstdlib>

// The reader receives only addresses, booking order, the two polarimeter
// outcomes and the public comparison signs. It cannot inspect either material.
struct Readout {
  uint16_t first = 65535, connected = 65535;
  std::vector<uint8_t> local, shared;
  static void set(std::vector<uint8_t> &word, int bit) {
    word[bit / 8] |= uint8_t(1u << (bit % 8));
  }
  void start(int horizon, int contacts, bool keep) {
    local.assign(4 * horizon, 0);
    if (keep)
      shared.assign((horizon * contacts + 7) / 8, 0);
  }
  void mark(int a, int b, int receiver, int clock, int sweep, int id, int cells,
            int contacts, std::vector<uint8_t> &reachable) {
    if (!shared.empty())
      set(shared, sweep * contacts + id);
    const bool path = reachable[a] || reachable[b];
    if (path)
      reachable[a] = reachable[b] = 1;
    if (a / 12 == receiver && b / 12 == receiver) {
      set(local, 32 * sweep + id / cells);
      if (first == 65535)
        first = clock;
      if (path && connected == 65535)
        connected = clock;
    }
  }
  void polar(int sweep, int detector) { set(local, 32 * sweep + 30 + detector); }
};

struct Settings {
  int sender, receiver, changed_port;
  bool identity;
};
static Settings observation;

static int setting(const char *name) {
  const char *value = std::getenv(name);
  if (!value)
    throw std::runtime_error(std::string("missing setting ") + name);
  return std::stoi(value);
}
