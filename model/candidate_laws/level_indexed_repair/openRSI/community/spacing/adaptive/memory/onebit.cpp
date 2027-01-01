// Four exact product signs with a stationary two-state controller?
// c++ -O3 -std=c++17 onebit.cpp -o onebit && ./onebit
#ifdef NDEBUG
#error Enable assertions.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <vector>

using namespace std;
constexpr int M = 1 << 17;
using Record = array<int, 3>;
vector<Record> positive, negative;

// Count two positives separated by phase increment d.
int pair_count(int d) {
    if (d % 2) return 8192;
    int n = 0;
    for (int m : {128, 65536}) {
        int r = d / 2 % m;
        n += max(0, m / 4 - min(r, m - r)) * (65536 / m);
    }
    return n;
}

// Starting phase 2i+p. Each test at phase shift u imposes one
// quarter-circle constraint on i, either mod 128 or mod 65536.
struct Arcs {
    int a = 0, small = 128, b = 0, large = 65536;

    void add(int u) {
        const int m = u % 2 ? 65536 : 128;
        int &left = m == 128 ? a : b;
        int &length = m == 128 ? small : large;
        const int x = (m + m / 4 - (u / 2) % m) % m;
        if (length == m) {
            length = m / 4;
            left = x;
            return;
        }
        int delta = (x + m - left) % m;
        if (delta < m / 2) {
            left = x;
            length = max(0, length - delta);
        } else {
            length = max(0, min(length, m / 4 + delta - m));
        }
    }

    int count() const {
        int n = (b + 128 - a) % 128;
        return (n + large) / 128 * small + min(small, (n + large) % 128) - min(small, n);
    }
};

// Arguments are consecutive gaps. Count starts on which every test is positive.
template<class... Gaps>
int hits(Gaps... gaps) {
    int result = 0;
    for (int p : {0, 1}) {
        Arcs r;
        int u = p;
        r.add(u);
        (r.add(u += gaps), ...);
        result += r.count();
    }
    return result;
}

void test_positive(int a, int b) {
    if (hits(a, b) != 2048) return;
    for (int k : {0, 1})
        if (hits(a, b, k ? b : a) == 512) positive.push_back({a, b, k});
}

void test_negative(int d, int c) {
    if (32768 - pair_count(d + c) - pair_count(c) + hits(d, c) != 18432) return;
    for (int l : {0, 1}) {
        int f = l ? c : d;
        // Count ---+ by inclusion-exclusion.
        if (32768 - pair_count(d + c + f) - pair_count(c + f) - pair_count(f)
            + hits(d, c + f) + hits(d + c, f) + hits(c, f) - hits(d, c, f) == 13824)
            negative.push_back({d, c, l});
    }
}

long long survivors[7] = {};

void combine(Record plus, Record minus) {
    const auto [a, b, k] = plus;
    const auto [d, c, l] = minus;
    const int e = k ? b : a, f = k ? c : d, g = l ? b : a;
    ++survivors[0];
    if (pair_count(b) - hits(d, b) != 6144) return;                       // -++
    ++survivors[1];
    if (hits(b, e) - hits(d, b, e) != 1536) return;                     // -+++
    ++survivors[2];
    if (pair_count(a + c) - hits(a, c) != 6144) return;                 // +-+
    ++survivors[3];
    if (hits(a, b + f) - hits(a, b, f) != 1536) return;                 // ++-+
    ++survivors[4];
    if (pair_count(b + f) - hits(d, b + f) - hits(b, f)
        + hits(d, b, f) != 4608) return;                                // -+-+
    ++survivors[5];
    if (hits(a + c, g) - hits(a, c, g) != 1536) return;                 // +-++
    ++survivors[6];
}

int main() {
    vector<int> even, near32, near96;
    for (int i = 0; i < M; ++i) {
        int diff = abs(pair_count(i) - 8192);
        assert(pair_count(i) == hits(i));
        if (!diff) {
            // Neither constant gap can pass the repeated-sign tests.
            assert(hits(i, i) != 2048 || hits(i, i, i) != 512);
            assert(32768 - pair_count(2*i) - pair_count(i) + hits(i, i) != 18432);
        }
        if (i % 2) continue;
        if (!diff) even.push_back(i);
        if (diff <= 32) near32.push_back(i);
        if (diff <= 96) near96.push_back(i);
    }
    assert(even.size() == 512 && near32.size() == 578 && near96.size() == 834);
    for (int x = 1; x < M; x += 2) {
        for (int v : near96) {
            test_positive(x, v);
            test_positive(x, (M + v - x) % M);
        }
        for (int v : near32) {
            test_negative(x, v);
            test_negative(x, (M + v - x) % M);
        }
    }
    for (int x : even)
        for (int y = 0; y < M; ++y) {
            test_positive(x, y);
            test_negative(x, y);
        }
    assert(positive.size() == 444812 && negative.size() == 12068);
    printf("Positive paths %zu, negative paths %zu\n", positive.size(), negative.size());

    // Index the negative paths by the gap used in the mixed triple test.
    vector<vector<Record>> by_c(M), by_d(M);
    vector<Record> even_c;
    for (auto r : negative) {
        const auto [d, c, l] = r;
        if (c % 2) by_c[c].push_back(r);
        else {
            assert(d % 2);
            by_d[d].push_back(r);
            even_c.push_back(r);
        }
    }
    for (auto r : positive) {
        const auto [a, b, k] = r;
        assert(a % 2);
        for (int v : near32)
            for (auto y : by_c[(M + v - a) % M]) combine(r, y);
        if (b % 2) {
            for (int v : near96)
                for (auto y : by_d[(M + v - b) % M]) combine(r, y);
        } else {
            for (auto y : even_c) combine(r, y);
        }
    }
    for (long long n : survivors) printf("%lld ", n);
    puts("");
    assert(survivors[5] == 9344 && survivors[6] == 0);
}
