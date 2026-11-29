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
struct Layout { int center, source[2], watched[5], crossing[2]; };

using Windows = std::array<uint8_t, 32>;
Windows windows(const Input &model, const Layout &layout, int arm, int side,
                int release, uint64_t seed) {
  Random rng{seed}, photometer{seed + 0xa9b054311ULL};
  const int ports = 12 * model.cells, home = 12 * layout.center;
  std::vector<int> touched(ports), sector(ports);
  std::vector<Vector> material(ports, model.eigen[1]);
  if (arm != 1) {
    const int source = 12 * layout.source[side];
    material[source] = model.eigen[0];
    material[source + 5] = model.eigen[2];
    touched[source] = touched[source + 5] = 1;
  }
  touched[home] = sector[home] = release;
  Windows counts{};
  const int sites[2] = {layout.watched[2 + side], layout.watched[3 - side]};
  for (int sweep = 0; sweep < horizon; ++sweep) {
    const int bin = (sweep / 4) * 2;
    for (int ix : model.order[sweep % 2]) {
      const auto &e = model.edges[ix];
      if (!(touched[e.a] || touched[e.b]))
        continue;
      const double p = sector[e.a] != sector[e.b] ? .5 :
                       minus_prob(material[e.a], material[e.b], true);
      if (rng.unit() >= p || p < 2e-13)
        continue;
      const int a = e.a / 12, b = e.b / 12;
      if ((e.a == layout.crossing[0] && e.b == layout.crossing[1]) ||
          (arm == 2 && ((a == layout.center && b == layout.watched[side]) ||
                        (b == layout.center && a == layout.watched[side]))))
        continue;
      if (a == b) {
        if (a == sites[0]) ++counts[bin];
        if (a == sites[1]) ++counts[16 + bin];
      }
      rotate(material[e.a], model.turn[e.kind][8][sector[e.a]], true);
      rotate(material[e.b], model.turn[e.kind][8][sector[e.b]], true);
      touched[e.a] = touched[e.b] = 1;
    }
    for (int s = 0; s < 2; ++s) {
      const double p = 2 * minus_prob(material[12 * sites[s]], model.eigen[1], true);
      if (photometer.unit() < p && p > 4e-13)
        ++counts[16*s + bin+1];
    }
  }
  return counts;
}

int main(int argc, char **argv) {
  if (argc != 5) return 2;
  Input board;
  load(board, argv[1]);
  Layout geo;
  std::ifstream f(argv[2], std::ios::binary);
  read_items(f,&geo,1);
  const int threads=std::stoi(argv[4]);
  if (threads<1 || threads>64) return 3;
  for (int arm, side, rel, n; std::cin >> arm >> side >> rel >> n;) {
    uint64_t seed;
    std::string label;
    std::cin >> seed >> label;
    std::vector<Windows> rows(n);
    std::vector<std::thread> workers;
    for (int i=0;i<threads;++i) {
      workers.emplace_back([&,i] {
        for (int j=i;j<n;j+=threads)
          rows[j]=windows(board,geo,arm,side,rel,seed+0xd1342543de82ef95ULL*(j+1));
      });
    }
    for (auto &w:workers) w.join();
    std::ofstream out(std::string(argv[3])+"/"+label,std::ios::binary);
    out.write(reinterpret_cast<const char*>(rows.data()),rows.size()*sizeof(Windows));
    if (!out) return 4;
  }
  return 0;
}
