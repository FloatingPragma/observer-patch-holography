#include <cassert>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
template <class T>
vector<T> read(const string& f, size_t n) {
    vector<T> r(n);
    ifstream input(f,ios::binary);
    input.read(reinterpret_cast<char*>(r.data()), sizeof(T)*n);
    if(input.gcount()!=sizeof(T)*n || input.peek()!=EOF) {cerr<<f<<endl; abort();}
    return r;
}
int main(int argc, char** argv) {
    string archive(argv[1]), run(argv[2]), path=archive+"/"+run+"/material/", api=archive+"/api/"+run+"/";
    size_t N=stoul(argv[3]), C=stoul(argv[4]), K=stoul(argv[5]), expected=stoul(argv[6]);
    auto keys=read<uint64_t>(path+"keys.u64",N);
    auto graph=read<array<uint32_t,3>>(path+"neighbors.u32",N);
    auto rev=read<array<uint8_t,3>>(path+"reverse.u8",N);
    auto core=read<uint8_t>(path+"core-mask.u8",N);
    auto rows=read<array<uint8_t,48>>(path+"rows.u8",N);
    auto electric=read<array<int8_t,8>>(path+"electric.i8",N);
    vector<int> d(N,-1), bare(N,-1);
    vector<uint8_t> spread(N,0);
    vector<uint32_t> q{uint32_t(C)};
    vector<int> sizes(K+1), bsizes(K+1);
    d[C]=0;
    for(size_t p=0; p<q.size(); ++p) {
        auto u=q[p];
        assert(core[u]);
        int layer=d[u];
        sizes[layer]++;
        if(layer==K) continue;
        for(int j=0; j<3; ++j) {
            uint32_t v=graph[u][j];
            auto k=rev[u][j];
            assert(v<N && k<3 && graph[v][k]==u);
            if(((rows[u][7]>>j)&1)==0 || ((rows[v][7]>>k)&1)==0) continue;
            if(d[v]<0) {
                q.push_back(v);
                d[v]=layer+1;
            }
            if(d[v]==layer+1) spread[v]|=(u==C ? 1<<j : spread[u]);
        }
    }
    size_t multi=0;
    array<int,4> ingress{};
    array<size_t,3> reached{}, absent{};
    for(auto u:q) multi+=(spread[u] & (spread[u]-1))!=0;
    assert(q.size()==expected);
    ifstream f(api+"version-entries.bin", ios::binary);
    vector<bool> seen(N);
    for(int k=0; k<=K; ++k) {
        for(int j=0; j<sizes[k]; ++j) {
            uint64_t key;
            uint8_t code;
            f.read(reinterpret_cast<char*>(&key), 8);
            f.read(reinterpret_cast<char*>(&code), 1);
            size_t i=lower_bound(keys.begin(),keys.end(),key)-keys.begin();
            assert(f && i<N && keys[i]==key && core[i] && !seen[i] && d[i]==k && (code&3)==rows[i][0]);
            auto port=i==C ? 3 : __builtin_ctz(spread[i]);
            assert((code>>2)==port);
            seen[i]=true;
            ingress[port]++;
        }
    }
    assert(f.peek()==EOF);
    for(size_t i=0; i<N; ++i) if(core[i]) {
        auto &c=seen[i]?reached:absent;
        assert(rows[i][47]==1);
        if(rows[i][2]==2 && electric[i][6]==-3) c[0]++;
        else if(rows[i][2]==2 && electric[i][6]==0) c[1]++;
        else if(rows[i][2]==1 && electric[i][6]==1) c[2]++;
    }
    q={uint32_t(C)};
    bare[C]=0;
    for(size_t p=0; p<q.size(); ++p) {
        auto u=q[p]; auto layer=bare[u];
        assert(core[u]);
        ++bsizes[layer];
        if(layer==K) continue;
        for(auto v:graph[u]) if(bare[v]<0) {
            q.push_back(v); bare[v]=layer+1;
        }
    }
    assert(bsizes[0]==1);
    for(int k=1; k<=K; ++k) assert(bsizes[k]==3*k);
    for(size_t i=0; i<N; ++i) assert(bool(core[i])==(bare[i]>=0));
    cout<<"reached "<<expected<<" bare "<<q.size()<<" last "<<sizes[K]<<" ties "<<multi<<endl;
    cout<<"ingress"; for(auto a:ingress) cout<<' '<<a; cout<<endl;
    cout<<"reached charges"; for(auto a:reached) cout<<' '<<a; cout<<endl;
    cout<<"unreached charges"; for(auto a:absent) cout<<' '<<a; cout<<endl;
}
