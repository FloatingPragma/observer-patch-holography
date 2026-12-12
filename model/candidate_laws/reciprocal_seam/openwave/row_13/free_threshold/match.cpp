// Find all pairs of disjoint six-positive and two-lower inventories with a
// prescribed sum modulo p. Inputs are residues, so individual products fit.
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
using i64 = std::int64_t;
constexpr unsigned MASK = (1 << 23) - 1;
struct Entry {
    i64 value;
    int previous;
    std::uint8_t x, y, a, b;
};
int main() {
    int n, count;
    i64 p;
    if (!(std::cin >> n >> p >> count) || n > 80 || p <= 1 || p > (1LL<<55)) return 1;
    std::vector<i64> f(n), targets(count);
    for (auto& x: f) if (!(std::cin >> x) || x<0 || x>=p) return 2;
    for (auto& x: targets) if (!(std::cin >> x) || x<0 || x>=p) return 3;
    std::vector<int> head(MASK + 1, -1);
    std::vector<Entry> entries;
    entries.reserve(9500000);
    for (std::uint8_t i=0; i<n; ++i)
    for (std::uint8_t j=i+1; j<n; ++j)
    for (std::uint8_t a=0; a<n; ++a) {
        if (a==i || a==j) continue;
        for (std::uint8_t b=a+1; b<n; ++b) {
            if (b==i || b==j) continue;
            auto v=(f[i]+f[j]+6*p-3*(f[a]+f[b]))%p;
            auto& h=head[v&MASK];
            entries.push_back({v,h,i,j,a,b});
            h=static_cast<int>(entries.size()-1);
        }
    }
    for (int i=0; i<n; ++i)
    for (int j=i+1; j<n; ++j)
    for (int k=j+1; k<n; ++k)
    for (int l=k+1; l<n-2; ++l) {
        auto v=(f[i]+f[j]+f[k]+f[l])%p;
        for (int t=0; t<count; ++t) {
            auto want=targets[t]-v;
            if (want<0) want+=p;
            for (int e=head[want&MASK];e>=0;e=entries[e].previous) {
                const auto& z=entries[e];
                if (z.value!=want || z.x<=l) continue;
                if (z.a==i || z.a==j || z.a==k || z.a==l) continue;
                if (z.b==i || z.b==j || z.b==k || z.b==l) continue;
                std::cout << t << ' ' << i << ' ' << j << ' ' << k << ' ' << l
                          << ' ' << int(z.x) << ' ' << int(z.y)
                          << ' ' << int(z.a) << ' ' << int(z.b) << '\n';
            }
        }
    }
}
