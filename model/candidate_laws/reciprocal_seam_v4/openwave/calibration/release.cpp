// Three identical uppers, no field. Storage uses increasing occupied ranks.
// Input is the priority order and the integer source built in release.py.
#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <vector>

using Amplitude = std::complex<double>;
using State = std::vector<Amplitude>;

int pairs(int i) { return i * (i-1) / 2; }
int triples(int i) { return i * (i-1) * (i-2) / 6; }
int index3(int x, int y, int z) { return x + pairs(y) + triples(z); }

void mix(Amplitude &a, Amplitude &b, double sign) {
    Amplitude d = (a-b)*Amplitude(.5,sign*.5);
    a -= d;
    b += d;
}

void visit(State &v, int n, int j, double sign, bool free_contact=false) {
    if (free_contact) {
        // Determinant of the one-body gate on a doubly occupied bond.
        for (int x=0; x<j; ++x) v[index3(x,j,j+1)] *= Amplitude(0,-1);
        for (int z=j+2; z<n; ++z) v[index3(j,j+1,z)] *= Amplitude(0,-1);
    }
    // Only change a rank with exactly one occupied endpoint.
    for (int z=j+3; z<n; ++z)
        for (int y=j+2; y<z; ++y)
            mix(v[index3(j,y,z)],v[index3(j+1,y,z)],sign);
    for (int z=j+2; z<n; ++z)
        for (int x=0; x<j; ++x)
            mix(v[index3(x,j,z)],v[index3(x,j+1,z)],sign);
    for (int i=0; i<pairs(j); ++i)
        mix(v[triples(j)+i], v[triples(j+1)+i], sign);
}

void record(const State &v, const std::vector<int> &perm, int stop) {
    double total=0, center=0, span=0, close=0, compact=0, wide=0, consecutive=0;
    for (int z=2; z<int(perm.size()); ++z)
        for (int y=1; y<z; ++y)
            for (int x=0; x<y; ++x) {
                double p=std::norm(v[index3(x,y,z)]);
                if (p==0) continue;
                int a=perm[x], b=perm[y], c=perm[z];
                if (a>b) std::swap(a,b);
                if (b>c) std::swap(b,c);
                if (a>b) std::swap(a,b);
                int gap=std::max(b-a,c-b)-1;
                total+=p;
                center+=p*(a+b+c)/3;
                span+=p*(c-a+1);
                if (gap==0) consecutive+=p;
                if (gap<10) close+=p;
                if (gap<64) compact+=p;
                if (gap<104) wide+=p;
            }
    std::cout<<stop<<" "<<total<<" "<<center<<" "<<span<<" "<<consecutive
             <<" "<<close<<" "<<compact<<" "<<wide<<"\n";
}

int main() {
    int n,k,m,stops;
    if (!(std::cin>>n>>k>>m>>stops) || n<3 || n>457) return 1;
    std::vector<int> prefix(k), sweep(n-1), id(n), perm(n);
    for (int &j:prefix) std::cin>>j;
    for (int &j:sweep) std::cin>>j;
    std::iota(id.begin(),id.end(),0);
    perm=id;
    State v(triples(n));
    for (int i=0; i<m; ++i) {
        int x,y,z;
        double a,b;
        if (!(std::cin>>x>>y>>z>>a>>b) || x<0 || x>=y || y>=z || z>=n) return 2;
        v[index3(x,y,z)]=Amplitude(a,b);
    }
    double sq=0;
    for (const auto &a:v) sq+=std::norm(a);
    for (auto &a:v) a/=std::sqrt(sq);
    for (int j:prefix) if (j<0 || j+1>=n) return 3;
    for (int j:sweep) if (j<0 || j+1>=n) return 3;
    for (auto it=prefix.rbegin(); it!=prefix.rend(); ++it) visit(v,n,*it,-1);
    std::cout<<std::setprecision(16);
    record(v,id,0);
    // Full swaps form a permutation. Compare the identical prepared input.
    for (int t=1; t<=stops; ++t) {
        for (int j:sweep) std::swap(perm[j],perm[j+1]);
        if (t==40 || t==stops) {
            std::vector<int> dest(n);
            for (int i=0; i<n; ++i) dest[perm[i]]=i;
            record(v,dest,-t);
        }
    }
    // Evolve the free control first. Re-create the prepared input from its
    // nonzero amplitudes to avoid keeping a second full triple array.
    std::vector<std::pair<int,Amplitude>> start;
    for (int i=0; i<int(v.size()); ++i) if (v[i]!=Amplitude{}) start.emplace_back(i,v[i]);
    for (int t=1; t<=stops; ++t) {
        for (int j:sweep) visit(v,n,j,1,true);
        if (t==40 || t==stops) record(v,id,-t-stops);
    }
    std::fill(v.begin(),v.end(),Amplitude{});
    for (auto [i,a]:start) v[i]=a;
    for (int t=1; t<=stops; ++t) {
        for (int j:sweep) visit(v,n,j,1);
        if (t==1 || t%10==0 || t==stops) record(v,id,t);
    }
}
