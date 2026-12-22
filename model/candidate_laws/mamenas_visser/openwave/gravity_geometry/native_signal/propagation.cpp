// Stochastic first-passage records from a released Mamenas–Visser formation.
// Only a source preparation and passive local counters supplement the scheduled
// law.
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using Vector = std::array<double, 6>;
struct Contact {
  int32_t a, b, kind;
};
using Matrix = std::array<double, 9>;
struct Input {
  int32_t cells = 0, count = 0;
  int shots = 8, incumbent = 0, probe_cell = -1;
  std::array<int, 2> cap_ports{0, 1};
  std::vector<Contact> edges;
  std::array<std::vector<int32_t>, 2> order;
  std::array<std::array<std::array<Matrix, 2>, 9>, 144> turn;
  std::array<Vector, 3> eigen;
  std::array<std::vector<uint8_t>, 2> labels;
  std::array<std::array<std::vector<Vector>, 3>, 2> cuts;
};
template <class T> void read_items(std::ifstream &f, T *data, size_t n) {
  f.read(reinterpret_cast<char *>(data), sizeof(T) * n);
  if (!f)
    throw std::runtime_error("incomplete board");
}
void load(Input &m, const std::string &path) {
  std::ifstream f(path, std::ios::binary);
  read_items(f, &m.cells, 1);
  read_items(f, &m.count, 1);
  if (m.cells < 1 || m.cells > 320 || m.count < 30 * m.cells ||
      m.count > 36 * m.cells)
    throw std::runtime_error("board dimensions");
  m.edges.resize(m.count);
  read_items(f, m.edges.data(), m.count);
  for (auto &v : m.order) {
    v.resize(m.count);
    read_items(f, v.data(), m.count);
  }
  read_items(f, m.turn.data(), m.turn.size());
  read_items(f, m.eigen.data(), 3);
  for (size_t s = 0; s < 2; ++s) {
    m.labels[s].resize(12 * m.cells);
    read_items(f, m.labels[s].data(), 12 * m.cells);
    for (auto &v : m.cuts[s]) {
      v.resize(12 * m.cells);
      read_items(f, v.data(), 12 * m.cells);
    }
  }
  if (f.peek() != std::ifstream::traits_type::eof())
    throw std::runtime_error("extra input");
}
struct Random {
  uint64_t x;
  uint64_t next() {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
  double unit() { return (next() >> 11) * 0x1.0p-53; }
  int eight(double p) {
    if (p == .5)
      return __builtin_popcount(static_cast<unsigned>(next() & 255));
    if (p <= 2e-13)
      return 0;
    // Inverse CDF of Binomial(8,p), using one uniform variate.
    const double q = 1 - p, qq = q * q, q4 = qq * qq, odds = p / q;
    double weight = q4 * q4, cdf = weight, u = unit();
    for (int k = 0; k < 8; ++k) {
      if (u < cdf)
        return k;
      weight *= odds * (8 - k) / (k + 1);
      cdf += weight;
    }
    return 8;
  }
};
void rotate(Vector &v, const Matrix &r, bool complex) {
  for (int o = 0; o < (complex ? 6 : 3); o += 3) {
    double x = v[o], y = v[o + 1], z = v[o + 2];
    for (int j = 0; j < 3; ++j)
      v[o + j] = r[3 * j] * x + r[3 * j + 1] * y + r[3 * j + 2] * z;
  }
}
double minus_prob(const Vector &a, const Vector &b, bool complex) {
  double re = 0, im = 0;
  for (int k = 0; k < 3; ++k) {
    re += a[k] * b[k];
    if (complex) {
      re += a[k + 3] * b[k + 3];
      im += a[k] * b[k + 3] - a[k + 3] * b[k];
    }
  }
  return std::clamp((1 - re * re - im * im) * .5, 0., .5);
}
struct Job {
  std::string tag;
  int env, mode, source, age, reps, horizon;
  uint64_t seed;
};
struct Records {
  uint16_t source_pair = 65535, precursor_minus = 65535;
  std::array<std::vector<uint16_t>, 8> cells;
};
Records trial(const Input &m, const Job &j, int number) {
  Random rng{j.seed + 0xd1342543de82ef95ULL * (number + 1)};
  int nport = m.cells * 12;
  bool archived = j.env == 2 || j.env == 3, complex = j.env == 3 || j.env == 5;
  std::vector<uint8_t> sector(nport, j.env == 4), touched(nport, archived);
  std::vector<Vector> v(nport,
                        j.env == 5 ? m.eigen[1] : Vector{1, 0, 0, 0, 0, 0});
  if (archived) {
    int age = j.age == 0 ? 0 : (j.age == 9 ? 1 : 2);
    v = m.cuts[j.env - 2][age];
    sector = m.labels[j.env - 2];
  }
  if (j.env == 1) {
    sector[m.incumbent] = 1;
    touched[m.incumbent] = 1;
  }
  Records rec;
  int channels = m.shots == 1 ? 8 : 4;
  for (int k = 0; k < channels; ++k)
    rec.cells[k].assign(m.cells, k == 2 || k == 3 ? 0 : j.horizon + 1);
  std::vector<int> fluence(m.cells, 0);
  Random photometer{j.seed + 0xd1342543de82ef95ULL * (number + 1) +
                    0x7c63a1fa5bULL};
  const int begins = j.env == 1 ? 0 : j.age;
  for (int n = begins; n < j.age + j.horizon; ++n) {
    if (n == j.age) {
      int address = 12 * j.source;
      if (j.mode == 1 || j.mode == 3) {
        sector[address] ^= 1;
        touched[address] = 1;
      }
      if (j.mode == 2) {
        v[address] = {0, 1, 0, 0, 0, 0};
        touched[address] = 1;
      }
      if (j.mode >= 4) {
        int code = j.mode - 4;
        if (j.mode >= 8) {
          double t = j.mode == 8 ? -1. / 24 : 1. / 24, u = rng.unit();
          code =
              u < 4. / 9 + t ? 0 : (u < 6. / 9 ? 1 : (u < 8. / 9 - t ? 2 : 3));
        }
        static constexpr int pairs[4][2] = {{0, 1}, {0, 2}, {1, 1}, {1, 2}};
        rec.source_pair = code;
        rec.precursor_minus = code == 2 ? 0 : rng.next() & 1ULL;
        for (int k = 0; k < 2; ++k) {
          int port = address + m.cap_ports[k];
          v[port] = m.eigen[pairs[code][k]];
          touched[port] = pairs[code][k] != 1;
        }
      }
      if (m.probe_cell >= 0) {
        if (j.env != 5 || j.mode < 4 || m.probe_cell == j.source)
          throw std::runtime_error("separate probe requires a distinct collar in the calibrated host");
        int probe_port = 12 * m.probe_cell;
        sector[probe_port] ^= 1;
        touched[probe_port] = 1;
      }
    }
    int t = n - j.age + 1;
    for (const int idx : m.order[n % 2]) {
      const auto &contact = m.edges[idx];
      int a = contact.a, b = contact.b;
      if (!(touched[a] || touched[b]))
        continue;
      double prob =
          sector[a] != sector[b] ? .5 : minus_prob(v[a], v[b], complex);
      int count = m.shots == 8 ? rng.eight(prob) : (rng.unit() < prob);
      if (!count)
        continue;
      if (t > 0) {
        int ca = a / 12, cb = b / 12;
        if (ca == cb) {
          rec.cells[0][ca] = std::min<uint16_t>(rec.cells[0][ca], t);
          if (m.shots == 1) {
            fluence[ca] += count;
            if (fluence[ca] >= 8)
              rec.cells[6][ca] = std::min<uint16_t>(rec.cells[6][ca], t);
            if (fluence[ca] >= 32)
              rec.cells[7][ca] = std::min<uint16_t>(rec.cells[7][ca], t);
          }
          if (t >= 12 && t <= 40)
            rec.cells[2][ca] += count;
          if (t >= 41 && t <= 64)
            rec.cells[3][ca] += count;
        } else {
          rec.cells[1][ca] = std::min<uint16_t>(rec.cells[1][ca], t);
          rec.cells[1][cb] = std::min<uint16_t>(rec.cells[1][cb], t);
        }
      }
      if (j.mode != 3) {
        rotate(v[a], m.turn[contact.kind][m.shots == 1 ? 8 : count][sector[a]],
               complex);
        rotate(v[b], m.turn[contact.kind][m.shots == 1 ? 8 : count][sector[b]],
               complex);
        touched[a] = touched[b] = 1;
      }
    }
    if (j.env == 6 && std::all_of(rec.cells[0].begin(), rec.cells[0].end(),
                                  [t](uint16_t value) { return value <= t; }))
      break;
    if (t > 0 && m.shots == 1) {
      const Vector standard =
          j.env == 5 ? m.eigen[1] : Vector{1, 0, 0, 0, 0, 0};
      for (int c = 0; c < m.cells; ++c) {
        double prob = 2 * minus_prob(v[12 * c], standard, complex);
        if (prob <= 4e-13)
          prob = 0;
        for (int k = 4; k < 6; ++k)
          if (photometer.unit() < prob)
            rec.cells[k][c] = std::min<uint16_t>(rec.cells[k][c], t);
      }
    }
  }
  return rec;
}
int main(int argc, char **argv) {
  if (argc != 5 && argc != 7 && argc != 9 && argc != 10) {
    std::cerr << "board jobs output_dir threads\n";
    return 2;
  }
  Input m;
  load(m, argv[1]);
  if (argc >= 7) {
    m.shots = std::stoi(argv[5]);
    m.incumbent = 12 * std::stoi(argv[6]);
  }
  if (argc >= 9) {
    m.cap_ports = {std::stoi(argv[7]), std::stoi(argv[8])};
  }
  if (argc == 10) {
    m.probe_cell = std::stoi(argv[9]);
    if (m.probe_cell < 0 || m.probe_cell >= m.cells)
      throw std::runtime_error("probe cell outside board");
  }
  if ((m.shots != 1 && m.shots != 8) || m.incumbent < 0 ||
      m.incumbent >= 12 * m.cells)
    throw std::runtime_error("invalid instrument");
  std::ifstream taskfile(argv[2]);
  if (!taskfile)
    throw std::runtime_error("jobs missing");
  Job j;
  while (taskfile >> j.tag >> j.env >> j.mode >> j.source >> j.age >> j.reps >>
         j.horizon >> j.seed) {
    std::vector<Records> data(j.reps);
    std::atomic<int> next{0};
    std::vector<std::thread> workers;
    for (int i = 0; i < std::stoi(argv[4]); ++i)
      workers.emplace_back([&] {
        for (int k = next++; k < j.reps; k = next++)
          data[k] = trial(m, j, k);
      });
    for (auto &w : workers)
      w.join();
    std::ofstream f(std::string(argv[3]) + "/" + j.tag + ".raw",
                    std::ios::binary);
    for (const auto &r : data) {
      f.write(reinterpret_cast<const char *>(&r.source_pair), 2);
      f.write(reinterpret_cast<const char *>(&r.precursor_minus), 2);
      for (const auto &a : r.cells)
        f.write(reinterpret_cast<const char *>(a.data()), a.size() * 2);
    }
    if (!f)
      throw std::runtime_error("cannot save receipts");
    std::cout << j.tag << " " << j.reps << "\n" << std::flush;
  }
}
