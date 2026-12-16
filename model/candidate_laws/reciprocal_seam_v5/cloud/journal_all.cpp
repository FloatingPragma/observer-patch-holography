// All origin/receiver pairs on complete Levels 1-4. No terminal label enters an origin.
#include <array>
#include <vector>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <cstdint>
#include <string>
#include <algorithm>
using Index=uint32_t;
using Word=uint16_t;
using Row=std::array<uint8_t,48>;
using Link=std::array<Index,3>;
using Back=std::array<uint8_t,3>;
template<typename T>
std::vector<T> read(const std::string& path, Index n){
    std::vector<T> v(n);
    std::ifstream input(path,std::ios::binary);
    if (!input.read(reinterpret_cast<char*>(v.data()),n*sizeof(T)) || input.peek()!=EOF)
        throw std::runtime_error("Journal input differs in length");
    return v;
}
int main(int argc,char **argv) try {
    if(argc!=4) throw std::runtime_error("journal-all DATA OWNERS OUTPUT");
    const std::string path=std::string(argv[1])+"/";
    Index n=std::stoul(argv[2]);
    if(!n || n>5120)throw std::runtime_error("All-pairs limit");
    auto rows=read<Row>(path+"rows.u8",n);
    auto edges=read<Link>(path+"neighbors.u32",n);
    auto reverse=read<Back>(path+"reverse.u8",n);
    for(Index i=0;i<n;++i) for(unsigned s=0;s<3;++s){
        auto j=edges[i][s];auto t=reverse[i][s];
        if(j>=n || t>2 || rows[i][47]!=1 || rows[i][0]>2 || reverse[j][t]!=s ||
            ((rows[i][4+s]>>4)!=(rows[j][4+t]>>4)))throw std::runtime_error("Bad enrolled edge");
        if((rows[i][4+s]>>4)==3)edges[i][s]=n;
    }
    std::vector<Word> book(size_t(n)*n,65535);
    std::vector<Index> queue(n),d(n),last(n);
    uint64_t stored=0;
    for(Index root=0;root<n;++root){
        std::fill(d.begin(),d.end(),n);
        Index size=1;queue[0]=root;d[root]=0;
        for(Index j=0;j<size;++j){
            auto i=queue[j];
            for(auto k:edges[i]) if(k<n && d[k]==n){
                queue[size++]=k;d[k]=d[i]+1;
            }
        }
        stored+=size;
        for(Index j=0;j<size;++j){
            auto i=queue[j];unsigned slot=3;
            if(i!=root)for(unsigned s=0;s<3;++s){
                auto k=edges[i][s];
                if(k<n && d[k]+1==d[i]){slot=s;break;}
            }
            if((slot==3)!=(i==root) || d[i]>=4095)throw std::runtime_error("Bad supplier");
            book[size_t(i)*n+root]=Word((d[i]<<4)|(unsigned(rows[root][0])<<2)|slot);
            last[i]=std::max(last[i],d[i]);
        }
    }
    std::ofstream f(argv[3],std::ios::binary);
    if(!f.write(reinterpret_cast<const char*>(book.data()),book.size()*sizeof(Word)))throw std::runtime_error("Output");
    std::cout<<"{\"memberships\":"<<stored<<",\"seal_min\":"<<1+*std::min_element(last.begin(),last.end())
             <<",\"seal_max\":"<<1+*std::max_element(last.begin(),last.end())<<",\"receivers\":"<<n<<"}\n";
    return 0;
} catch (const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
