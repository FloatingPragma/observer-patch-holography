// Enumerate second bookings with exact integer lower bounds in billionths.
// Each output key combines a placement of nine, the probe and a terminal
// charge reading. Neutral occupied sites and vacancies remain distinguishable.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
using namespace std;
using Int = int64_t;
constexpr int modes = 26;
using Lines = array<Int, modes>;
using Key = array<unsigned char, 10>;

struct Hash {
    size_t operator()(const Key &v) const noexcept {
        size_t h = 0;
        for (int x : v) h = 257*h + x;
        return h;
    }
};
struct Option {
    int a, b;
    Int mid, low;
    Lines components;
};
struct Enumeration {
    vector<Option> rows;
    unordered_map<Key,__uint128_t,Hash> seen;
    int word;
    Int leaves = 0, accepted = 0;
    void walk(int start, Int budget, Int loose, Key current,
              const Lines &sum, __uint128_t used = 0) {
        {
            ++leaves;
            Int allowance = budget;
            for (auto z : sum) allowance += abs(z);
            if (allowance >= 0) {
                ++accepted;
                // Sort by holder, retaining charge. Probe remains at the end.
                Key x=current;
                sort(x.begin(), x.end()-1);
                seen[x]|=__uint128_t(1)<<word;
            }
        }
        for (int j=start; j<(int)rows.size(); ++j) {
            const auto &r=rows[j];
            if (r.low>loose) break;
            auto ends=(__uint128_t(1)<<r.a) | (__uint128_t(1)<<r.b);
            if (ends & used) continue;
            bool left=false,right=false;
            Key next=current;
            for (int t=0;t<10;++t) {
                if (current[t]/3==r.a) {
                    next[t]+=3*(r.b-r.a);
                    left=true;
                } else if (current[t]/3==r.b) {
                    next[t]+=3*(r.a-r.b);
                    right=true;
                }
            }
            if (!left && !right) continue;
            Lines updates;
            for (int k=0;k<modes;++k) updates[k]=sum[k]+r.components[k];
            walk(j+1,budget-r.mid,loose-r.low,next,updates,used|ends);
        }
    }
};
int main(){
    ios_base::sync_with_stdio(false);
    cin.tie(nullptr);
    Enumeration e;
    Int cap; int n;
    while (cin>>e.word>>cap>>n) {
        Key current;
        for(auto &x:current){int y;cin>>y;x=y;}
        e.rows.resize(n);
        for(auto &r:e.rows){
            cin>>r.a>>r.b>>r.mid;
            r.low=r.mid;
            for(auto &v:r.components){cin>>v;r.low-=abs(v);}
        }
        if(!cin) return 2;
        sort(e.rows.begin(),e.rows.end(),[](auto &a,auto &b){return a.low<b.low;});
        e.walk(0,cap,cap,current,Lines{});
    }
    cout<<e.leaves<<" "<<e.accepted<<" "<<e.seen.size()<<"\n";
    for(const auto &[v,mask]:e.seen) {
        cout.write(reinterpret_cast<const char *>(v.data()),v.size());
        for(int i=0;i<11;++i) cout.put(static_cast<char>(mask>>(8*i)));
    }
}
