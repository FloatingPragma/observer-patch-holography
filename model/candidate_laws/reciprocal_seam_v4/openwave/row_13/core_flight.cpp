// Contraction onto a finite interval for the registered three charged stocks.
#include <array>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <vector>
using C = std::complex<double>;
using Gate = std::array<C, 4>;
using Pair = std::array<int, 2>;
struct Rim { int seat, delta, side; };
struct Layer {
    // Keep separate rank passes even when two price increments coincide.
    std::array<std::vector<Pair>, 3*81> turns;
    std::vector<int> signs;
    std::vector<Rim> rims;
};
constexpr int slope[3][3] = {{-27,11,9}, {5,-21,9}, {5,3,-15}};
int main() {
    int radius, writes, sign, electric, gap;
    std::cin >> radius >> writes >> sign >> electric >> gap;
    const int n = 2*radius+1, count = n*(n-1)*(n-2)/6;
    auto seat = [=](int x,int y,int z,int r) {
        return x+y*(y-1)/2+z*(z-1)*(z-2)/6+count*r;
    };
    std::vector<int> slot(n+1);
    for (auto& t : slot) std::cin >> t;
    const int max_price=47*radius;
    std::vector<C> table(2*max_price+1);
    for (auto& z : table) {
        double a,b;
        std::cin >> a >> b;
        z=C(a,b);
    }
    std::array<Gate,81> gates;
    for (auto& g : gates)
        for (auto& z : g) {
            double a,b;
            std::cin >> a >> b;
            z = C(a,b);
        }
    std::vector<C> v(3*count), phase(3*count);
    std::array<Layer,7> layer;
    std::vector<int> near;
    v[seat(radius-1,radius,radius+1,1)] = 1;
    for (int r=0;r<3;++r) for(int z=2;z<n;++z)
    for(int y=1;y<z;++y) for(int x=0;x<y;++x) {
        int j=seat(x,y,z,r);
        int pos[3]={x,y,z};
        auto price = [&](int l) {
            int q=0;
            for(int a=0;a<3;++a) q+=slope[l][a]*(pos[a]-radius);
            return q*electric;
        };
        phase[j]=table[max_price+price(r)];
        if (z-y<gap && y-x<gap) near.push_back(j);
        for(int a=0;a<3;++a) {
            auto& turn=layer[slot[pos[a]+1]];
            if (a<2 && pos[a]+1==pos[a+1]) {
                if (r==a) turn.turns[81*a+40+price(a+1)-price(a)].push_back({j,j+count});
                if (r!=a && r!=a+1 && sign==-1) turn.signs.push_back(j);
            } else if (pos[a]+1<n) {
                int stride = a==0 ? 1 : a==1 ? y : z*(z-1)/2;
                turn.turns[81*a+40+slope[r][a]*electric].push_back({j,j+stride});
            }
        }
        if (x==0) layer[slot[0]].rims.push_back({j,40+slope[r][0]*electric,0});
        if (z==n-1) layer[slot[n]].rims.push_back({j,40+slope[r][2]*electric,1});
    }
    std::cout << std::setprecision(17);
    for (int t=0;t<writes;++t) {
        auto& l=layer[t%7];
        double loss=0;
        for (auto edge : l.rims) {
            auto& p=v[edge.seat];
            const auto& g=gates[edge.delta];
            loss+=std::norm(p)*std::norm(g[edge.side ? 2 : 1]);
            p*=g[edge.side ? 0 : 3];
        }

        for (int j:l.signs) v[j]*=C(0,-1);
        for(int k=0;k<3*81;++k) {
            const auto& g=gates[k%81];
            for(auto ij:l.turns[k]) {
                C a=v[ij[0]], b=v[ij[1]];
                v[ij[0]]=g[0]*a+g[1]*b;
                v[ij[1]]=g[2]*a+g[3]*b;
            }
        }
        for (int j=0;j<3*count;++j) v[j]*=phase[j];
        double compact=0;
        for (int j:near) compact+=std::norm(v[j]);
        std::cout << loss << ' ' << compact << '\n';
    }
}
