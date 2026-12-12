// Alternative traversal of the Level 202 native receipts. Read each reporting
// endpoint and each sender exactly once. The Python wrapper checks all inputs.
#include <array>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#ifdef __APPLE__
#include <CommonCrypto/CommonDigest.h>
#else
#include <openssl/sha.h>
#endif

using namespace std;
using Byte = uint8_t;
using Electric = array<int8_t,8>;
using Row = array<Byte,48>;
using Peers = array<uint32_t,3>;
using Key = uint64_t;

void check(bool ok) {
    if (!ok) throw runtime_error("Unexpected native record");
}

template<class T> const T *map_file(const string &path, size_t n) {
    int fd = open(path.c_str(), O_RDONLY);
    if (fd < 0) throw runtime_error("Cannot open "+path);
    struct stat info;
    check(fstat(fd,&info)==0 && size_t(info.st_size)==n*sizeof(T));
    auto p = mmap(nullptr,info.st_size,PROT_READ,MAP_PRIVATE,fd,0);
    close(fd);
    check(p!=MAP_FAILED);
    return static_cast<const T *>(p);
}

// Rebuild a sharp draw only at endpoints of accepted bookings. A prepared
// single has three +1 levels, one zero, and one -3. Both strict partners use
// a common bit. Include the terminating zero byte of each domain label.
int draw(int shot, unsigned i, const Key *keys, const Row *r, const Peers *g, Key seed) {
    if (r[i][0]==r[i][1] && r[i][0]!=1) return r[i][0]==2 ? -3 : 0;
    const bool formed = r[i][0]!=r[i][1];
    const char *label = formed ? "reciprocal-seam-electric" : "reciprocal-seam-electric-stock";
    const size_t length = strlen(label)+1;
    Byte message[96], hash[32];
    memcpy(message,label,length);
    Key left = keys[i], right = formed ? keys[g[i][r[i][3]]] : 0;
    const bool flip = formed && left>right;
    if (flip) swap(left,right);
    for (;;) {
        Key tuple[] = {seed,Key(shot),left,right};
        memcpy(message+length,tuple,sizeof(tuple));
#ifdef __APPLE__
        CC_SHA256(message,CC_LONG(length+sizeof(tuple)),hash);
#else
        SHA256(message,length+sizeof(tuple),hash);
#endif
        if (formed) return ((hash[0]&1)^flip) ? 0 : -3;
        if (hash[0]!=255) {
            constexpr int levels[] = {1,1,1,0,-3};
            return levels[hash[0]%5];
        }
        ++right;
    }
}

template<class T> void print(const T &row) {
    for (auto count : row) cout << count << ' ';
    cout << '\n';
}

int main(int argc,char **argv) try {
    if (argc!=4) throw runtime_error("Expected material directory, owner count and seed");
    const string dir=string(argv[1])+"/";
    const unsigned n=stoul(argv[2]);
    const Key seed=stoull(argv[3]);
    uint16_t test=1;
    check(*reinterpret_cast<Byte*>(&test)==1 && n<100000000);
    auto core=map_file<Byte>(dir+"core-mask.u8",n);
    auto g=map_file<Peers>(dir+"neighbors.u32",n);
    auto r=map_file<Row>(dir+"rows.u8",n);
    auto e=map_file<Electric>(dir+"electric.i8",n);
    auto keys=map_file<Key>(dir+"keys.u64",n);
    int strict=0, quiet=0, abstain=0, moved=0;
    int cross=0, crossStrict=0, crossBooking=0, crossMove=0;
    int issuer=0, transfer=0, noStrict=0, noStrictMoved=0;
    int original=0, third=0, singles=0, equal=0, falseNeg=0, falsePos=0;
    int joint[3][7][25]={}, hits[7][4]={}, distinct[7][3]={};
    for (unsigned i=0;i<n;++i) {
        if (!core[i]) continue;
        const bool formed = r[i][0]!=r[i][1];
        if (formed) check(r[i][3]<3 && g[i][r[i][3]]<n);
        for (int s=0;s<3;++s) {
            const unsigned j=g[i][s];
            check(j<n);
            bool birth=formed && r[i][3]==s;
            if (!core[j]) {
                ++cross;
                crossStrict += birth;
                crossBooking += e[i][7]==s;
                crossMove += e[i][7]==s && e[i][3]!=e[i][4];
            } else if (birth) {
                ++strict;
                moved += e[i][5]!=e[i][6];
            } else if (e[i][s]==-128) ++abstain;
            else {
                check(e[i][s]==0);
                ++quiet;
            }
        }
        const int s=e[i][7];
        if (s<0) continue;
        check(s<3);
        // Start with an electric reservation where the local incoming copy
        // is absent. Only after selecting this end, check its issuer status.
        if (r[i][37+s]!=255 || !core[g[i][s]]) continue;
        check(r[i][22]==1);
        ++issuer;
        const unsigned j=g[i][s];
        const int t=e[j][7];
        check(t>=0 && t<3 && g[j][t]==i && r[j][37+t]!=255);
        const bool otherFormed=r[j][0]!=r[j][1];
        if (otherFormed) check(formed && r[j][3]==t && r[i][3]==s);
        const int delta=e[j][6]-e[i][6];
        check(delta==e[j][4]-e[j][3]);
        if (!formed) {
            ++noStrict;
            noStrictMoved += delta!=0;
            if (r[j][0]==1) {
                ++singles;
                equal += delta==0;
            }
        } else if (otherFormed) ++original;
        else ++third;
        transfer += delta!=0;
        falseNeg += delta!=0 && e[i][3]==0;
        falsePos += delta==0 && e[i][3]!=0;
        const int category=otherFormed ? 6 : r[j][1]+3*int(formed);
        check(r[j][1]<=2);
        int d[3];
        for (int shot=0;shot<3;++shot) {
            const int a=shot ? draw(shot,i,keys,r,g,seed) : e[i][6];
            const int b=shot ? draw(shot,j,keys,r,g,seed) : e[j][6];
            check(-3<=a && a<=1 && -3<=b && b<=1);
            ++joint[shot][category][5*(a+3)+b+3];
            d[shot]=b-a;
        }
        ++hits[category][(d[0]!=0)+(d[1]!=0)+(d[2]!=0)];
        const bool allEqual=d[0]==d[1] && d[0]==d[2];
        const bool anyEqual=d[0]==d[1] || d[0]==d[2] || d[1]==d[2];
        ++distinct[category][allEqual ? 0 : anyEqual ? 1 : 2];
    }
    check((strict|quiet|abstain|moved)%2==0);
    print(array<int,4>{strict/2,quiet/2,abstain/2,moved/2});
    print(array<int,4>{cross,crossStrict,crossBooking,crossMove});
    print(array<int,10>{issuer,transfer,noStrict,noStrictMoved,original,third,singles,equal,falseNeg,falsePos});
    for (auto &shot:joint) for (auto &category:shot) print(category);
    for (auto &category:hits) print(category);
    for (auto &category:distinct) print(category);
    return 0;
} catch (const exception &error) {
    cerr << error.what() << '\n';
    return 1;
}
