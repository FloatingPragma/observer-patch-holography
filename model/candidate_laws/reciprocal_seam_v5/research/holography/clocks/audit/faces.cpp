// Independent exact check of seven distances in four maximum coordinates.
// Each of 81 bits represents a face of the intersection box.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <fstream>
#include <map>

using namespace std;
using Bits = __uint128_t;
using Point = array<int,4>;
using Ranges = array<int,7>;
constexpr int D = 3728;
constexpr int N = 81;
constexpr Bits all = (Bits(1) << N) - 1;

struct Masks {
    Bits low[4]{}, high[4]{}, degree[5]{};
    constexpr Masks() {
        for (int k=0; k<N; ++k) {
            int n=k, d=0;
            for (int i=0; i<4; ++i, n/=3) {
                if (n%3==0) low[i] |= Bits(1)<<k;
                else if (n%3==1) high[i] |= Bits(1)<<k;
                else ++d;
            }
            degree[d] |= Bits(1)<<k;
        }
    }
};
constexpr Masks masks;
array<Point,7> panel{{
    {0,0,0,0}, {1,-1,1,1}, {1,1,-1,1}, {1,1,1,-1},
    {D, D-2, D-4, D-4}, {D-1, D-3, D-5, D-5}, {D+1,D-1,D-5,D-3}
}};

Bits feasible(const Ranges& r, bool signed_faces) {
    Point lo{}, hi{};
    Bits faces = all;
    for (int i=0; i<4; ++i) {
        int a = -r[0], b = r[0];
        for (int j=1; j<7; ++j) {
            a=max(a,panel[j][i]-r[j]);
            b=min(b,panel[j][i]+r[j]);
        }
        if (a>b) return 0;
        if (a==b) faces &= masks.low[i];
        lo[i]=a;
        hi[i]=b;
    }
    for (int j=0; j<7; ++j) {
        Bits cover=0;
        for (int i=0; i<4; ++i) {
            int x=panel[j][i];
            int sign=j<4 ? 1 : -1;
            if (signed_faces ? sign*(lo[i]-x)==r[j] : abs(x-lo[i])==r[j])
                cover |= masks.low[i];
            if (signed_faces ? sign*(hi[i]-x)==r[j] : abs(x-hi[i])==r[j])
                cover |= masks.high[i];
        }
        faces &= cover;
    }
    return faces;
}
int count(Bits z) {
    return __builtin_popcountll(uint64_t(z)) + __builtin_popcountll(uint64_t(z>>64));
}
int main(int argc, char** argv) {
    assert(argc==3);
    bool signed_faces = argv[2][0]=='g';
    int shift = signed_faces ? 3 : atoi(argv[2]);
    if (signed_faces) {
        panel[5][3] = D-3;
        panel[6][3] = D-5;
        if (argv[2][1]=='5') {
            for (int j=4; j<7; ++j) --panel[j][3];
        }
    }
    assert(shift==2 || shift==3);
    for (int j=4; j<7; ++j) panel[j][1]+=2-shift;
    ifstream file(argv[1],ios::binary);
    assert(file);
    unsigned char buf[11 * 16384];
    long rows=0, no_face=0, dims[5]{}, corners[17]{}, excess=0;
    map<Ranges, pair<int,int>> finite;
    unsigned last=0, first_bad=0;
    unsigned first[5]{};
    map<unsigned,Ranges> isolated;
    while (file) {
        file.read(reinterpret_cast<char*>(buf),sizeof(buf));
        assert(file.gcount()%11==0);
        for (int i=0; i<file.gcount(); i+=11) {
            auto p=buf+i;
            unsigned key=p[0]+256u*p[1]+65536u*p[2]+16777216u*p[3];
            assert(!rows || key>last);
            last=key;
            ++rows;
            int c=p[4]+256*p[5], b=p[6]+256*p[7], z=p[8];
            Ranges r{{c,c,c,c,b,b,b}};
            for (int j : {1,2,3,5,6}) {
                assert(z%3!=1);
                r[j]+=1-z%3;
                z/=3;
            }
            assert(z==0);
            Bits good=feasible(r,signed_faces);
            if (!good) {
                if (!no_face++) first_bad=key;
                continue;
            }
            int d=4;
            while (!(good & masks.degree[d])) --d;
            if (!dims[d]++) first[d]=key;
            int v=count(good & masks.degree[0]);
            assert(1<=v && v<=16);
            ++corners[v];
            if (!d) {
                isolated[key]=r;
                auto& pair=finite[r];
                pair.first=v;
                if (++pair.second>v) ++excess;
            }
        }
    }
    assert(file.eof());
    printf("{\"rows\":%ld,\"no_face\":%ld,\"first_bad\":%u,",rows,no_face,first_bad);
    printf("\"finite_vectors\":%zu,\"unavoidable_collisions\":%ld,",finite.size(),excess);
    printf("\"max_dimension\":[%ld,%ld,%ld,%ld,%ld],",dims[0],dims[1],dims[2],dims[3],dims[4]);
    printf("\"examples\":[%u,%u,%u,%u,%u],",first[0],first[1],first[2],first[3],first[4]);
    printf("\"valid_corner_histogram\":[");
    for (int i=0; i<=16; ++i) printf("%s%ld",i?",":"",corners[i]);
    printf("],\"isolated\":{");
    bool sep=false;
    for (const auto& [key,r] : isolated) {
        printf("%s\"%u\":[%d,%d,%d,%d,%d,%d,%d]",sep?",":"",key,
               r[0],r[1],r[2],r[3],r[4],r[5],r[6]);
        sep=true;
    }
    printf("}}\n");
}
