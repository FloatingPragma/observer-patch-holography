// Reuse the formation's exact probability, real/complex turn, reader and RNG.
#if defined(__clang__)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wreturn-type"
#endif
#define main unused_formation_main
#include "../../native_signal/propagation.cpp"
#undef main
#if defined(__clang__)
#pragma clang diagnostic pop
#endif

struct Chamber {
  std::array<std::array<Vector, 3>, 2> lines;
  std::array<std::array<Matrix, 2>, 4> turn;
};
using Census = std::array<uint64_t, 20>;

int choose_source(Random &rng, int source) {
  if (source < 4)
    return source;
  const double t = source == 4 ? -1. / 24 : 1. / 24;
  const double sample = rng.unit();
  if (sample < 4. / 9 + t)
    return 0;
  if (sample < 6. / 9)
    return 1;
  return sample < 8. / 9 - t ? 2 : 3;
}

Census measure(const Chamber &chamber, int order, int category, int release,
               int source, int start, int stop, uint64_t seed) {
  constexpr int pairs[4][2] = {{0, 1}, {0, 2}, {1, 1}, {1, 2}};
  constexpr int ports[4][2] = {{0, 1}, {1, 2}, {0, 3}, {2, 3}};
  constexpr int steps[2][4] = {{0, 1, 2, 3}, {1, 0, 3, 2}};
  const std::array<int, 4> sectors{0, release, 0, category};
  Census census{};
  for (int n = start; n < stop; ++n) {
    Random rng{seed + 0xd1342543de82ef95ULL * (n + 1)};
    const int label = choose_source(rng, source);
    std::array<Vector, 4> material{
        chamber.lines[0][pairs[label][0]], chamber.lines[0][1],
        chamber.lines[0][pairs[label][1]], chamber.lines[category][1]};
    unsigned word = 0;
    for (int k = 0; k < 4; ++k) {
      const int edge = steps[order][k];
      const int a = ports[edge][0], b = ports[edge][1];
      const double probability = sectors[a] != sectors[b]
                                     ? .5
                                     : minus_prob(material[a], material[b], true);
      const double innovation = rng.unit();
      if (probability <= 2e-13 || innovation >= probability)
        continue;
      word |= 1u << k;
      rotate(material[a], chamber.turn[edge][sectors[a]], true);
      rotate(material[b], chamber.turn[edge][sectors[b]], true);
    }
    ++census[word];
    ++census[16 + label];
  }
  return census;
}

int main(int argc, char **argv) {
  if (argc != 3)
    return 2;
  std::ifstream fixture(argv[1], std::ios::binary);
  Chamber chamber;
  read_items(fixture, chamber.lines.data(), chamber.lines.size());
  read_items(fixture, chamber.turn.data(), chamber.turn.size());
  if (fixture.peek() != std::ifstream::traits_type::eof())
    return 3;
  const int threads = std::stoi(argv[2]);
  if (threads < 1 || threads > 64)
    return 4;
  int order, category, release, source, n;
  uint64_t seed;
  while (std::cin >> order >> category >> release >> source >> n >> seed) {
    std::vector<Census> partial(threads);
    std::vector<std::thread> workers;
    for (int i = 0; i < threads; ++i) {
      workers.emplace_back([&, i] {
        partial[i] = measure(chamber, order, category, release, source,
                             i * n / threads, (i + 1) * n / threads, seed);
      });
    }
    for (auto &worker : workers)
      worker.join();
    Census total{};
    for (const auto &batch : partial)
      for (size_t k = 0; k < total.size(); ++k)
        total[k] += batch[k];
    for (auto count : total)
      std::cout << count << " ";
    std::cout << "\n";
  }
}
