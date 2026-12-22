// Local material propagation and independent stopped-clock readouts.
#if defined(__clang__)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wreturn-type"
#endif
#define main upstream_formation_entry
#include "../../native_signal/propagation.cpp"
#undef main
#if defined(__clang__)
#pragma clang diagnostic pop
#endif

constexpr int horizon = 32;
constexpr int timeout = horizon + 1;
constexpr int stations = 5;
struct Layout {
  int center, source[2], watched[stations], crossing[2];
};
struct Clocks {
  std::array<std::array<Vector, 2>, 2> detectors;
  double probability[2][horizon + 2][2];
};
using Row = std::array<uint8_t, 17>;

void clock_bank(const Input &model, Clocks &hands) {
  for (int sector = 0; sector < 2; ++sector) {
    Vector hand = hands.detectors[sector][0];
    for (int t = 0; t <= horizon + 1; ++t) {
      for (int quadrature = 0; quadrature < 2; ++quadrature)
        hands.probability[sector][t][quadrature] =
            1.0 - 2.0 * minus_prob(hand, hands.detectors[sector][quadrature], true);
      rotate(hand, model.turn[11][8][sector], true);
    }
  }
}

Row observe(const Input &model, const Layout &layout, const Clocks &hands,
            int intervention, int placement, int source, int release, uint64_t seed) {
  Random propagation{seed}, photometer{seed + 0xa9b054311ULL}, clock{seed + 0x8410ae49ULL};
  constexpr int pairs[4][2] = {{0, 1}, {0, 2}, {1, 1}, {1, 2}};
  int label = source;
  if (source >= 4) {
    const double t = source == 4 ? -1. / 24 : 1. / 24;
    const double u = propagation.unit();
    label = u < 4. / 9 + t ? 0 : u < 6. / 9 ? 1 : u < 8. / 9 - t ? 2 : 3;
  }
  const int ports = 12 * model.cells, emitter = 12 * layout.center;
  std::vector<uint8_t> touched(ports, 0), sector(ports, 0);
  std::vector<Vector> material(ports, model.eigen[1]);
  for (int j = 0; j < 2; ++j) {
    const int p = 12 * layout.source[placement] + (j ? 5 : 0);
    material[p] = model.eigen[pairs[label][j]];
    touched[p] = pairs[label][j] != 1;
  }
  touched[emitter] = sector[emitter] = release;
  Row row{};
  row.fill(timeout);
  row[0] = label;
  std::vector<int> station(model.cells, -1);
  for (int i = 0; i < stations; ++i)
    station[layout.watched[i]] = i;
  for (int t = 1; t <= horizon; ++t) {
    for (const int index : model.order[(t-1) % 2]) {
      const auto &edge = model.edges[index];
      const int a = edge.a, b = edge.b;
      if (!(touched[a] || touched[b]))
        continue;
      const double p = sector[a] != sector[b] ? .5 : minus_prob(material[a], material[b], true);
      if (propagation.unit() >= p || p < 2e-13)
        continue;
      const bool boundary = a == layout.crossing[0] && b == layout.crossing[1];
      if (boundary) {
        if (row[11] == timeout)
          row[11] = t;
        if (intervention != 1)
          continue; // The antipodal generator is zero on both material blocks.
      }
      const int receiver = station[a / 12];
      if (receiver >= 0 && a / 12 == b / 12 && row[1 + receiver] == timeout)
        row[1 + receiver] = t;
      const int kind = boundary ? 11 : edge.kind;
      rotate(material[a], model.turn[kind][8][sector[a]], true);
      rotate(material[b], model.turn[kind][8][sector[b]], true);
      touched[a] = touched[b] = 1;
    }
    for (int i = 0; i < stations; ++i) {
      const int p = 12 * layout.watched[i];
      const double dark = 2.0 * minus_prob(material[p], model.eigen[1], true);
      if (photometer.unit() < dark && dark > 4e-13 && row[6 + i] == timeout)
        row[6 + i] = t;
    }
  }
  for (int i = 0; i < stations; ++i) {
    row[12 + i] = 0;
    for (int s = 0; s < 2; ++s) {
      const int t = std::min(horizon, int(row[1 + i])) + (intervention == 2 && s == 0);
      for (int q = 0; q < 2; ++q)
        if (clock.unit() < hands.probability[s][t][q])
          row[12 + i] |= 1u << (2 * s + q);
    }
  }
  return row;
}

int main(int argc, char **argv) {
  if (argc != 5)
    return 2;
  Input model;
  load(model, argv[1]);
  Layout layout;
  Clocks hands;
  std::ifstream plan(argv[2], std::ios::binary);
  read_items(plan, &layout, 1);
  read_items(plan, hands.detectors.data(), 2);
  if (plan.peek() != std::ifstream::traits_type::eof())
    return 3;
  clock_bank(model, hands);
  const int threads = std::stoi(argv[4]);
  if (threads < 1 || threads > 64)
    return 4;
  for (int change, side, source, release, n; std::cin >> change >> side >> source >> release >> n;) {
    uint64_t seed;
    std::string label;
    std::cin >> seed >> label;
    std::vector<Row> rows(n);
    std::vector<std::thread> pool;
    for (int lane = 0; lane < threads; ++lane) {
      pool.emplace_back([&, lane] {
        for (int j = lane; j < n; j += threads)
          rows[j] = observe(model, layout, hands, change, side, source, release,
                            seed + 0xd1342543de82ef95ULL * (j + 1));
      });
    }
    for (auto &thread : pool)
      thread.join();
    std::ofstream out(std::string(argv[3]) + "/" + label, std::ios::binary);
    out.write(reinterpret_cast<const char *>(rows.data()), rows.size() * sizeof(Row));
    if (!out)
      return 5;
  }
}
