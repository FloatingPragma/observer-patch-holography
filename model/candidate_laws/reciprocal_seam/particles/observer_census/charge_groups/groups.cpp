// Sequential archive pass. Count each undirected reporting seam once, and
// each length-two path once by its middle owner and two local slots.
#include "../free_field/mesh.hpp"
int main(int argc,char**argv) try{
    check(argc==3,"groups MATERIAL N");
    string folder=string(argv[1])+"/";
    Id n=stoul(argv[2]);
    auto core=readfile<Byte>(folder+"core-mask.u8",n);
    auto e=readfile<array<int8_t,8>>(folder+"electric.i8",n);
    auto peer=readfile<array<Id,3>>(folder+"neighbors.u32",n);
    auto reverse=readfile<array<Byte,3>>(folder+"reverse.u8",n);
    auto keys=readfile<U64>(folder+"keys.u64",n);
    auto charge=[&](Id x){
        int q=e[x][6];
        check(q==-3||q==0||q==1,"Outside charge menu");
        return q;
    };
    U64 counts[4][3][3][3]={};
    U64 witness[4][3][3][3][3]={};
    auto code=[](int v){return v==-3?0:v==0?1:2;};
    auto count=[&](int size,Id a,Id b,Id c){
        int x=code(charge(a)),y=size>1?code(charge(b)):0,z=size>2?code(charge(c)):0;
        if(counts[size][x][y][z]++==0){
            auto &w=witness[size][x][y][z];
            w[0]=keys[a];w[1]=keys[b];w[2]=keys[c];
        }
    };
    for(Id x=0;x<n;x++)if(core[x]){
        count(1,x,x,x);
        Id seen[3];int degree=0;
        for(int s=0;s<3;s++){
            Id y=peer[x][s];
            check(y<n && x!=y,"Invalid neighbour");
            if(!core[y]||e[x][s]==-128)continue;
            auto t=reverse[x][s];
            check(t<3 && peer[y][t]==x && reverse[y][t]==s && int(e[x][s])==-int(e[y][t]),"Reciprocity");
            if(keys[x]<keys[y])count(2,x,y,y);
            for(int k=0;k<degree;k++){
                check(seen[k]!=y,"Double neighbour");
                count(3,x,seen[k],y);
            }
            seen[degree++]=y;
        }
    }
    for(int n=1;n<=3;n++)for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++)
        if(auto t=counts[n][i][j][k]){
            cout<<n<<" "<<i<<" "<<j<<" "<<k<<" "<<t;
            for(auto x:witness[n][i][j][k])cout<<" "<<x;
            cout<<'\n';
        }
    return 0;
}catch(const exception &e){cerr<<e.what()<<endl;return 1;}
