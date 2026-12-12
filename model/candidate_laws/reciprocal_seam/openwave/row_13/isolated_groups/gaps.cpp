// Nearest disconnected three-triple records at four specified stationary prices.
// All inputs are integer numerators. Triple codes have the weak position first.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <string>
using Int = __int128_t;
constexpr int N=80, T=183, F=3*T;
Int read_int() {
    std::string s;
    std::cin>>s;
    assert(std::cin && !s.empty() && s.size()<=26);
    Int v=0;
    for (char ch:s) if(ch!='-')v=v*10+(ch-'0');
    return s[0]=='-' ? -v : v;
}
void print_int(Int n) {
    if(n<0){std::cout<<'-';n=-n;}
    if(n>=10)print_int(n/10);
    std::cout<<char(n%10+'0');
}
Int H[N][N], self[2][F], field[2][F][N], cross_term[2][2][F][F];
int tri[F][3], link[N][N], gap[T][T];
struct Nearest {
    Int aim, value=0;
    int i=0,j=0,k=0,p=0;
    void record(Int v,int x,int y,int z,int w){
        value=v;i=x;j=y;k=z;p=w;
    }
    void print(){
        assert(value>0);
        print_int(value-aim);
        std::cout<<' '<<i<<' '<<j<<' '<<k<<' '<<p<<'\n';
    }
} below[2][2],above[2][2];
int main(){
    for(auto& row:H)for(auto& h:row)h=read_int();
    for(auto& row:link)for(auto& v:row)std::cin>>v;
    for(int t=0;t<T;t++){
        int a[3];
        for(int& v:a)std::cin>>v;
        for(int j=0;j<3;j++)for(int k=0;k<3;k++)tri[3*t+j][k]=a[(j+k)%3];
    }
    for(int s=0;s<2;s++)for(int r=0;r<2;r++){
        auto v=read_int();
        above[s][r].aim=below[s][r].aim=v;
        above[s][r].value=Int(1)<<105;
    }
    for(int i=0;i<T;i++)for(int j=0;j<T;j++){
        int d=2;
        for(int u:tri[3*i])for(int v:tri[3*j])d=std::min(d,u==v?0:link[u][v]?1:2);
        gap[i][j]=d;
    }
    auto q=[](int s,int k){return k?1:s?0:-3;};
    for(int s=0;s<2;s++)for(int i=0;i<F;i++){
        for(int p=0;p<N;p++)for(int k=0;k<3;k++)field[s][i][p]+=q(s,k)*H[tri[i][k]][p];
        for(int k=0;k<3;k++)self[s][i]+=q(s,k)*field[s][i][tri[i][k]];
        for(int u=0;u<2;u++)for(int j=0;j<F;j++)for(int k=0;k<3;k++)
            cross_term[s][u][i][j]+=2*q(u,k)*field[s][i][tri[j][k]];
    }
    long long count=0;
    for(int a=0;a<T;a++)for(int b=a+1;b<T;b++)for(int c=0;c<T;c++){
        if(!gap[a][b]||!gap[a][c]||!gap[b][c])continue;
        if(gap[a][b]+gap[a][c]+gap[b][c]<5)continue;
        bool inside[N]={};
        for(int t:{a,b,c})for(int u:tri[3*t])inside[u]=true;
        int outside[N], n=0;
        for(int p=0;p<N;p++)if(!inside[p])outside[n++]=p;
        assert(n==71);
        count+=27*n;
        for(int i=3*a;i<3*a+3;i++)for(int j=3*b;j<3*b+3;j++)for(int k=3*c;k<3*c+3;k++){
            auto cost=[&](int s){return self[s][i]+self[s][j]+self[1-s][k]+cross_term[s][s][i][j]+cross_term[s][1-s][i][k]+cross_term[s][1-s][j][k];};
            auto offer=[&](int s,Int v,int p){
                for(int u=0;u<2;u++){
                    auto& low=below[s][u]; auto& high=above[s][u];
                    if(v<=low.aim && v>low.value)low.record(v,i,j,k,p);
                    if(v>=high.aim && v<high.value)high.record(v,i,j,k,p);
                }
            };
            offer(0,cost(0),outside[0]);
            Int base=cost(1);
            for(int l=0;l<n;l++){
                int p=outside[l];
                Int v=base+9*H[p][p]-6*(field[1][i][p]+field[1][j][p]+field[0][k][p]);
                offer(1,v,p);
            }
        }
    }
    std::cout<<count<<'\n';
    for(int s=0;s<2;s++)for(int r=0;r<2;r++){
        below[s][r].print();above[s][r].print();
    }
}
