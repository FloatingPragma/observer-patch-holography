// Independent audit of exported 35-vertex witnesses, using integer flows.
// Terminal labels are read as vertices 0..7. No table elimination is used.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <queue>

constexpr int n = 35, source = n, sink = n + 1, N = n + 2;
using Table = std::array<std::array<int, N>, N>;
using List = std::array<int, N>;

int main() {
    int size;
    while (std::cin >> size) {
        Table capacity{};
        int sum = 0;
        for (int i = 0; i < size; ++i) {
            int u, v, w;
            if (!(std::cin >> u >> v >> w)) return 1;
            assert(0 <= u && u < n && 0 <= v && v < n && u != v);
            assert(0 < w && w <= 129);
            capacity[u][v] += w;
            capacity[v][u] += w;
            sum += w;
        }
        assert(sum == 129 && size == 46);
        for (int mask = 1; mask < 128; ++mask) {
            Table graph = capacity;
            for (int i = 0; i < 8; ++i) {
                if (mask & (1 << i)) graph[source][i] = sum + 1;
                else graph[i][sink] = sum + 1;
            }
            Table residual = graph;
            List parent{};
            int flow = 0;
            for (;;) {
                parent.fill(-1);
                parent[source] = source;
                std::queue<int> q;
                q.push(source);
                while (!q.empty() && parent[sink] == -1) {
                    int u = q.front();
                    q.pop();
                    for (int v = 0; v < N; ++v)
                        if (parent[v] == -1 && residual[u][v] > 0) {
                            parent[v] = u;
                            q.push(v);
                        }
                }
                if (parent[sink] == -1) break;
                int step = sum + 1;
                for (int v = sink; v != source; v = parent[v])
                    step = std::min(step, residual[parent[v]][v]);
                for (int v = sink; v != source; v = parent[v]) {
                    residual[parent[v]][v] -= step;
                    residual[v][parent[v]] += step;
                }
                flow += step;
            }
            // Check a feasible flow and a separating cut at the same weight.
            int cut = 0;
            for (int u = 0; u < N; ++u) {
                int net = 0;
                for (int v = 0; v < N; ++v) {
                    int value = graph[u][v] - residual[u][v];
                    assert(value == residual[v][u] - graph[v][u]);
                    assert(value <= graph[u][v]);
                    net += value;
                    if (parent[u] >= 0 && parent[v] < 0) cut += graph[u][v];
                }
                assert(net == (u == source ? flow : (u == sink ? -flow : 0)));
            }
            assert(cut == flow && cut <= sum);
            std::cout << flow << (mask == 127 ? '\n' : ' ');
        }
    }
    return std::cin.eof() ? 0 : 1;
}
