#pragma once
// Closed comparison experiment. Inputs and layout are checked in surface.py.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

using U = uint32_t;
using L = uint64_t;
using Edge = std::array<U, 3>;
using Flux = std::array<int8_t, 8>;
constexpr U none = std::numeric_limits<U>::max();
constexpr U exit_gate = none - 1;

#pragma pack(push, 1)
struct Report {
  U name;
  uint16_t c, b;
  uint8_t lag;
  uint16_t marks;
  int version(unsigned j) const {
    if (!j)
      return c;
    if (j == 4)
      return b;
    constexpr int power[7] = {1, 1, 3, 9, 1, 27, 81};
    return (j < 4 ? c : b) + 1 - ((lag / power[j]) % 3);
  }
  int port(unsigned j) const { return (marks >> (2 + 2 * j)) & 3; }
};
#pragma pack(pop)
static_assert(sizeof(Report) == 11 && sizeof(Edge) == 12 && sizeof(Flux) == 8);
void require(bool ok, const char *msg) {
  if (!ok)
    throw std::runtime_error(msg);
}
template <typename T> class Input {
  const T *p;
  size_t len;

public:
  Input(const std::string &file, size_t n) : len(n * sizeof(T)) {
    int fd = open(file.c_str(), O_RDONLY);
    struct stat s{};
    require(fd >= 0 && fstat(fd, &s) == 0 && size_t(s.st_size) == len,
            "input size");
    void *addr = mmap(nullptr, len, PROT_READ, MAP_PRIVATE, fd, 0);
    close(fd);
    require(addr != MAP_FAILED, "mapping");
    p = static_cast<const T *>(addr);
  }
  Input(const Input &) = delete;
  Input &operator=(const Input &) = delete;
  ~Input() { munmap(const_cast<T *>(p), len); }
  const T &operator[](size_t k) const { return p[k]; }
};
