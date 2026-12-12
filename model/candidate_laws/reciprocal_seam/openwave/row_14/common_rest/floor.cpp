// Integer comparison for every six-colour, one-internal-lower assignment.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
using I = std::int64_t;
using Nine = std::array<int,9>;

int main() {
    constexpr int n=80;
    I g[n][n];
    int d[n][n];
    for (auto &r:g) for(auto &x:r) std::cin>>x;
    for (auto &r:d) for(auto &x:r) std::cin>>x;
    int size;
    if(!(std::cin>>size)) return 1;
    I best[6]={}, count[6]={};
    std::array<int,5> winner[6];
    for(int s=0; s<size; ++s) {
        Nine a;
        for(auto &x:a) if(!(std::cin>>x) || x<0 || x>=n) return 2;
        int clearance[n];
        I sum[n]={},base=0;
        for(int j=0;j<n;++j) {
            clearance[j]=n;
            for(auto x:a) {
                clearance[j]=std::min(clearance[j],d[j][x]);
                sum[j]+=g[j][x];
            }
        }
        for(auto x:a) base+=sum[x];
        // Start with nine +1 readings. Replace b by -3 and u,v by zero.
        for(auto b:a) for(auto u:a) for(auto v:a) {
            if(u>=v || b==u || b==v) continue;
            I cost=base-8*sum[b]-2*sum[u]-2*sum[v]+16*g[b][b]+g[u][u]+g[v][v]
                   +8*g[b][u]+8*g[b][v]+2*g[u][v];
            for(int j=0;j<n;++j) {
                int r=std::min(5,clearance[j]);
                if(!r) continue;
                I w=cost+9*g[j][j]-6*(sum[j]-4*g[j][b]-g[j][u]-g[j][v]);
                if(!count[r]++ || w<best[r]) {
                    best[r]=w;
                    winner[r]={s,b,u,v,j};
                }
            }
        }
    }
    for(int r=1;r<=5;++r) {
        if(!count[r]) return 3;
        std::cout<<count[r]<<' '<<best[r];
        for(auto x:winner[r]) std::cout<<' '<<x;
        std::cout<<'\n';
    }
}
