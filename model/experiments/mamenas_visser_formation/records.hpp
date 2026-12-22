#pragma once
// Literal per-cell observer histories. All probabilities come from the
// registered Kraus tables.
#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>
#include <vector>

using byte = uint8_t;
using U32 = uint32_t;
using U64 = uint64_t;
constexpr U64 scale = U64(1) << 53;
struct Tables {
  byte root[20][3][2], edges[30][2], incident[12][5];
  double state[12][2][32][3];
  U64 negative[30][2][32][32], click[12][2][32];
  double turns[12][12][2][5][3][3];
  byte bit[30][2]{};
  explicit Tables(const std::string &path) {
    std::ifstream f(path, std::ios::binary);
    auto read = [&](auto &a) {
      f.read(reinterpret_cast<char *>(&a), sizeof(a));
    };
    read(root);
    read(edges);
    read(incident);
    read(state);
    read(negative);
    read(click);
    read(turns);
    if (!f || f.peek() != std::ifstream::traits_type::eof())
      throw std::runtime_error("Invalid table file");
    for (int i = 0; i < 30; ++i)
      for (int k = 0; k < 2; ++k) {
        auto a = incident[edges[i][k]];
        auto it = std::find(a, a + 5, i);
        if (it == a + 5)
          throw std::runtime_error("Missing incident seam");
        bit[i][k] = byte(1 << (it - a));
      }
  }
};

class FileMap {
  int fd;
  size_t size;

public:
  byte *data;
  FileMap(const std::string &path, size_t length, bool create) : size(length) {
    fd = open(path.c_str(), create ? (O_CREAT | O_EXCL | O_RDWR) : O_RDONLY,
              0644);
    if (fd < 0)
      throw std::runtime_error(path + ": " + strerror(errno));
    struct stat st{};
    if ((create && ftruncate(fd, length)) || fstat(fd, &st) ||
        size_t(st.st_size) != length)
      throw std::runtime_error(path + ": unexpected length");
    void *p = mmap(nullptr, length, create ? PROT_READ | PROT_WRITE : PROT_READ,
                   MAP_SHARED, fd, 0);
    if (p == MAP_FAILED)
      throw std::runtime_error("mmap " + path);
    data = static_cast<byte *>(p);
  }
  void flush() {
    if (msync(data, size, MS_SYNC) || fsync(fd))
      throw std::runtime_error("sync failed");
  }
  ~FileMap() {
    munmap(data, size);
    close(fd);
  }
};

U32 load_le(const byte *p, int n) {
  U32 v = 0;
  for (int j = 0; j < n; ++j)
    v |= U32(p[j]) << (8 * j);
  return v;
}
struct Peer {
  U32 cell;
  unsigned slot;
};
template <class Board>
Peer peer(const Board &t, unsigned depth, U32 c, unsigned e) {
  if (!depth)
    return {t.root[c][e][0], t.root[c][e][1]};
  unsigned k = c % 4;
  if (k == 3)
    return {(c & ~3u) + (e + 1) % 3, 1};
  if (e == 1)
    return {c | 3u, (k + 2) % 3};
  bool left = e == 0;
  auto g = peer(t, depth - 1, c / 4, left ? k : (k + 2) % 3);
  return {4 * g.cell + (left ? (g.slot + 1) % 3 : g.slot), left ? 2u : 0u};
}
U64 random_word(U64 seed, U32 cell, unsigned tag) {
  U64 z = (seed ^ ((U64(cell) << 9) | tag)) + UINT64_C(0x9e3779b97f4a7c15);
  z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
  z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
  return z ^ (z >> 31);
}
bool draw(U64 seed, U32 cell, unsigned tag, U64 cut) {
  return (random_word(seed, cell, tag) >> 11) < cut;
}
U64 cutoff(double p) {
  return U64(std::ceil(std::clamp(p, 0., 1.) * double(scale)));
}
void store_le(byte *p, int n, U32 v) {
  for (int j = 0; j < n; ++j)
    p[j] = byte(v >> (8 * j));
}
unsigned history(const Tables &t, unsigned port, U32 signs) {
  unsigned h = 0;
  for (int k = 0; k < 5; ++k)
    h |= ((signs >> t.incident[port][k]) & 1u) << k;
  return h;
}

double dot(const double *a, const double *b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
