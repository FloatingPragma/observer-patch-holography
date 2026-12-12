// Exact floors by number of components, companion address and minimum distance.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>

using Int = __int128_t;
constexpr int N=80, T=183, F=3*T;
Int parse() {
    std::string x;
    std::cin>>x;
    assert(std::cin && x.size()<27);
    Int v=0;
    for(char a:x) if(a!='-')v=10*v+(a-'0');
    return x[0]=='-' ? -v : v;
}
std::string decimal(Int v) {
    assert(v>0);
    std::string s;
    while(v) {s+=char('0'+v%10);v/=10;}
    std::reverse(s.begin(),s.end());
    return s;
}
struct Witness {
    Int price;
    int i,j,k;
    void offer(Int x,int a,int b,int c) {
        if(x<price || price==0) {price=x;i=a;j=b;k=c;}
    }
};
Int H[N][N], pairCost[2][F][F], probe[2][F][N], self[2][F];
int dist[N][N],tri[T][3],near[T][N],gap[T][T];
Witness best[2][4][N][N];
int main(){
    for(auto& row:H) for(auto& z:row)z=parse();
    for(auto& row:dist) for(auto& z:row)std::cin>>z;
    for(auto& t:tri)for(auto& z:t)std::cin>>z;
    assert(std::cin);
    for(int i=0;i<T;i++){
        for(int p=0;p<N;p++){
            near[i][p]=N;
            for(int x:tri[i])near[i][p]=std::min(near[i][p],dist[p][x]);
        }
    }
    for(int i=0;i<T;i++)for(int j=0;j<T;j++){
        gap[i][j]=N;
        for(int x:tri[j])gap[i][j]=std::min(gap[i][j],near[i][x]);
    }
    // A and B have like sign, C the other. 0 = neutral: A,B lower.
    for(int sign=0;sign<2;sign++)for(int i=0;i<F;i++){
        auto q=[&](int k, int a,int s){return k%3==a ? (s?0:-3):1;};
        for(int a=0;a<3;a++) {
            int x=tri[i/3][a],w=q(i,a,sign);
            for(int p=0;p<N;p++)probe[sign][i][p]-=6*w*H[x][p];
            for(int b=0;b<3;b++)self[sign][i]+=w*q(i,b,sign)*H[x][tri[i/3][b]];
            for(int j=0;j<F;j++)for(int b=0;b<3;b++){
                Int v=2*w*H[x][tri[j/3][b]];
                pairCost[sign][i][j]+=v*q(j,b,sign);
            }
        }
    }
    // Change the third weak slot to its opposite charge.
    static Int cross[2][F][F];
    for(int s=0;s<2;s++)for(int i=0;i<F;i++)for(int j=0;j<F;j++)
        cross[s][i][j]=pairCost[s][i][j]+(s?1:-1)*probe[s][i][tri[j/3][j%3]];
    long long counts[4]={};
    for(int a=0;a<T;a++)for(int b=a+1;b<T;b++){
        if(!gap[a][b])continue;
        for(int c=0;c<T;c++) {
            if(!gap[a][c]||!gap[b][c])continue;
            int contacts=(gap[a][b]==1)+(gap[b][c]==1)+(gap[a][c]==1);
            int m=std::max(1,3-contacts);
            counts[m]+=27;
            int d[N];
            for(int p=0;p<N;p++)d[p]=std::min(near[a][p],std::min(near[b][p],near[c][p]));
            Witness neutral{};
            for(int i=3*a;i<3*a+3;i++)for(int j=3*b;j<3*b+3;j++)for(int k=3*c;k<3*c+3;k++) {
                auto core=[&](int s){return self[s][i]+self[s][j]+self[1-s][k]+pairCost[s][i][j]+cross[s][i][k]+cross[s][j][k];};
                neutral.offer(core(0),i,j,k);
                Int x=core(1);
                for(int p=0;p<N;p++)if(d[p]){
                    Int v=x+probe[1][i][p]+probe[1][j][p]+probe[0][k][p]+9*H[p][p];
                    best[1][m][d[p]][p].offer(v,i,j,k);
                }
            }
            for(int p=0;p<N;p++)if(d[p])
                best[0][m][d[p]][p].offer(neutral.price,neutral.i,neutral.j,neutral.k);
        }
    }
    std::cout<<counts[1]<<" "<<counts[2]<<" "<<counts[3]<<"\n";
    for(int s=0;s<2;s++)for(int m=1;m<=3;m++)for(int d=1;d<N;d++)for(int p=0;p<N;p++){
        auto& z=best[s][m][d][p];
        if(z.price)std::cout<<s<<" "<<m<<" "<<d<<" "<<p<<" "<<decimal(z.price)<<" "<<z.i<<" "<<z.j<<" "<<z.k<<"\n";
    }
}
