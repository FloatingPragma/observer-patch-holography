// Single-thread streaming comparison. Inputs come from envelope.py.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <unordered_map>
#include <iostream>
#include <limits>
#include <vector>

using namespace std;
constexpr int S = 59049, W = (S+63)/64, B = 64;
using Row = array<int,20>;
using Vec = array<int,4>;
using Bits = array<uint64_t,W>;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits == 53);
double rate[3];
int adj[20][3];
array<Row,S> values;
array<Row,S> digits;
constexpr Vec minimum = {1,3,6,5};
constexpr Vec lower = {90000,100000,200000,60000};
constexpr Vec hundredths = {875,868,865,870};

// Positive partial sum for asin. The omitted tail increases on [0,1).
int transform(double x, int stop) {
    if (!(abs(x) > (lower[stop]+1)*1e-6 && abs(x)<0.699999)) abort();
    double z = x*x;
    double f = abs(x)*(1+z*(1./6+z*(3./40+z*(5./112+z*(35./1152+z*63./2816)))));
    if (!(f >= 0 && f < 1.5)) abort();
    return int(1000000*f);
}

void evaluate(int prefix) {
    for (int base=0; base<S; base+=B) {
        alignas(64) double stay[20][B], hop[20][B], ring[3][20][B];
        for (int i=0; i<20; ++i) {
            for (int b=0; b<B; ++b) {
                double x = rate[i<10 ? digits[prefix][i] : digits[min(base+b,S-1)][i-10]];
                stay[i][b] = 1-x;
                hop[i][b] = x/3;
            }
        }
        for (int h=0; h<5; ++h) {
            for (int i=0; i<20; ++i)
                for (int b=0; b<B; ++b) {
                    ring[0][i][b] = i==h;
                    ring[2][i][b] = 0;
                }
            int j = h;
            for (int n=1; n<=11; ++n) {
                auto &cur = ring[(n-1)%3], &prev = ring[(n+1)%3], &next = ring[n%3];
                double factor = n==1 ? 1 : 2;
                for (int i=0; i<20; ++i) {
                    auto [u,v,w] = adj[i];
                    for (int b=0; b<B; ++b) {
                        double s = cur[u][b]+cur[v][b]+cur[w][b];
                        next[i][b] = factor*(stay[i][b]*cur[i][b]+hop[i][b]*s)-prev[i][b];
                    }
                }
                if (n==4 || n==6 || n==9 || n==11) {
                    for (int b=0; b<B && base+b<S; ++b)
                        values[base+b][j] = transform(next[h][b],j/5);
                    j += 5;
                }
            }
        }
    }
}

// One bit per suffix. Bucket cumulative masks implement inclusive range queries.
constexpr int H = 1024, M = 1500000/H + 1;
struct Index {
    int col, radius, first, last;
    vector<Bits> rows;
    void build(int c, int r) {
        col=c; radius=r;
        first=M; last=0;
        for (const auto &row:values) {
            first=min(first,row[c]/H);
            last=max(last,row[c]/H);
        }
        rows.assign(last-first+2, Bits{});
        for (int i=0; i<S; ++i)
            rows[values[i][c]/H-first+1][i/64] |= uint64_t(1)<<(i%64);
        for (size_t j=1; j<rows.size(); ++j)
            for (int w=0; w<W; ++w) rows[j][w] |= rows[j-1][w];
    }
    void restrict_to(Bits &mask, int x) const {
        const auto &lo=rows[max(first,(x-radius)/H)-first];
        const auto &hi=rows[min(last,(x+radius)/H)-first+1];
        for (int w=0; w<W; ++w) mask[w] &= hi[w]^lo[w];
    }
};

int difference(const Row &a, const Row &b, int j) {
    int d=0;
    for (int h=5*j; h<5*j+5; ++h) d=max(d,abs(a[h]-b[h]));
    return max(0,d-2);
}

constexpr int cap=64;
int need(int d, int j) {
    int64_t bound=20000000000LL*hundredths[j];
    if (d==0) return cap+1;
    return int(min<int64_t>(cap+1, 1+bound/(65536LL*d*d)));
}

struct Item {
    int64_t count=0;
    int prefix, a, b;
    Vec gaps;
};
int code(Vec v) {
    int k=0;
    for (int d:v) k=k*(cap+2)+d;
    return k;
}

unordered_map<int,Item> table;
int main(int argc, char **argv) {
    if (argc!=6 && argc!=10) return 1;
    Vec probe{};
    int limit=atoi(argv[1]);
    Vec floor, radius;
    for (int j=0; j<4; ++j) {
        floor[j]=atoi(argv[j+2]);
        if (floor[j]<minimum[j] || floor[j]>cap) return 2;
        if (argc==10) {
            probe[j]=atoi(argv[j+6]);
            if (probe[j]<floor[j] || probe[j]>cap) return 2;
        }
        radius[j]=2;
        while (need(radius[j]-2,j)>floor[j]) ++radius[j];
    }
    for (double &x:rate) if (!(cin>>x && x>0.894 && x<0.954)) return 3;
    for (auto &row:adj) for (int &i:row) if (!(cin>>i && i>=0 && i<20)) return 4;
    for (int i=0; i<S; ++i) {
        int t=i;
        for (int j=0; j<10; ++j) { digits[i][j]=t%3; t/=3; }
    }
    array<Index,10> index;
    int prefix,n,processed=0,previous=-1;
    int64_t count=0, shortlisted=0, retained=0;
    while ((!limit || processed<limit) && cin>>prefix>>n) {
        if (prefix<=previous || prefix>=S || n<=0 || n>S) return 5;
        previous=prefix;
        evaluate(prefix);
        for (int c=10; c<20; ++c) index[c-10].build(c,radius[c/5]);
        int a=-1;
        for (int j=0; j<n; ++j) {
            int old=a;
            if (!(cin>>a && old<a && a<S)) return 6;
            ++count;
            Bits mask;
            mask.fill(~uint64_t(0));
            for (const auto &idx:index) idx.restrict_to(mask,values[a][idx.col]);
            if (!(mask[a/64] & (uint64_t(1)<<(a%64)))) abort();
            mask[a/64] ^= uint64_t(1)<<(a%64);
            for (int w=0; w<W; ++w) {
                for (auto word=mask[w]; word; word&=word-1) {
                    int b=w*64+__builtin_ctzll(word);
                    ++shortlisted;
                    Vec req{},gaps{};
                    bool keep=true;
                    for (int s:{2,3,1,0}) {
                        gaps[s]=difference(values[a],values[b],s);
                        req[s]=need(gaps[s],s);
                        if (req[s]<=floor[s]) {keep=false; break;}
                    }
                    if (!keep) continue;
                    ++retained;
                    if (argc==10 && req[0]>probe[0] && req[1]>probe[1] &&
                            req[2]>probe[2] && req[3]>probe[3])
                        cerr<<"pair "<<prefix<<" "<<a<<" "<<b<<"\n";
                    auto &entry=table[code(req)];
                    if (entry.count++==0) {
                        entry.prefix=prefix; entry.a=a; entry.b=b; entry.gaps=gaps;
                    }
                }
            }
        }
        ++processed;
        if (processed%100==0) cerr<<processed<<" "<<count<<" "<<shortlisted<<" "<<retained<<" "<<table.size()<<endl;
    }
    if (!limit && (!cin.eof() || processed!=2420 || count!=1185251)) return 7;
    cout<<processed<<" "<<count<<" "<<shortlisted<<" "<<retained<<" "<<table.size()<<"\n";
    for (auto &[key,e]:table) {
        cout<<e.count<<" "<<e.prefix<<" "<<e.a<<" "<<e.b;
        for (int d:e.gaps) cout<<" "<<d;
        cout<<"\n";
    }
}
