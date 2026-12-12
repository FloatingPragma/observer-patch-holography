// Degree, one-appointment comparisons, causal depths and exact two-face test.
#include "mesh.hpp"
#include <numeric>
#include <map>
#include <set>
#include <utility>

U64 token(U64 x){
    // Equal integer vectors have equal linear checksums, even modulo 2^64.
    // Every surviving candidate is compared in full below.
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}

int main(int argc,char**argv) try {
    check(argc==6,"measure MATERIAL WORK N F ARCS");
    string src=string(argv[1])+"/", out=string(argv[2])+"/";
    Id n=stoul(argv[3]),F=stoul(argv[4]),M=stoul(argv[5]);
    auto begin=readfile<Id>(out+"start",F+2);
    auto arcs=readfile<Arc>(out+"arcs",M);
    auto K=readfile<Id>(out+"corners",F+1);
    auto flux=readfile<array<int8_t,8>>(src+"electric.i8",n);
    check(begin.back()==M,"Invalid index");
    auto degree=[&](Id a){return begin[a+1]-begin[a];};
    vector<int> curl(F+1);
    vector<U64> sig(F+1);
    vector<Id> depth(F+1,missing),queue;
    queue.reserve(F+1); queue.push_back(0); depth[0]=0;
    for(Id pos=0;pos<queue.size();pos++){
        Id a=queue[pos];
        for(Id p=begin[a];p<begin[a+1];p++){
            Id b=arcs[p].other;
            if(depth[b]==missing){
                depth[b]=depth[a]+1;
                queue.push_back(b);
            }
        }
    }
    Id radius=depth[queue.back()];
    cerr<<"Dual breadth "<<queue.size()<<" maximum finite depth "<<radius<<endl;
    U64 curls=0,missingDepth=0;
    Id maxK=0;
    for(Id a=1;a<=F;a++){
        check(K[a]>=degree(a)&&K[a]>=5,"Area or boundary");
        maxK=max(maxK,K[a]);
        if(depth[a]==missing)missingDepth++;
        for(Id p=begin[a];p<begin[a+1];p++){
            auto [b,d]=arcs[p];
            int e=flux[d/3][d%3];
            check(e==0||e==3||e==-3,"Bad primary reading");
            curl[a]+=e;
            sig[a]+=token(b);
        }
        curls+=curl[a]!=0;
    }
    save(out+"depth",depth);save(out+"curl",curl);
    vector<U64> hist(radius+2),changes(radius+2);
    U64 tested=0,changed=0,fromZero=0;
    map<string,Id> sample;
    for(Id a=1;a<=F;a++)for(Id p=begin[a];p<begin[a+1];p++){
        auto [b,d]=arcs[p];
        if(b<=a)continue;
        Id rings=min(depth[a],depth[b]);
        if(rings==missing)rings=radius+1;
        tested++;hist[rings]++;
        if(rings==1)sample.emplace("rim",d);
        if(rings==radius)sample.emplace("deep",d);
        if(int64_t(curl[a])*K[b]!=int64_t(curl[b])*K[a]){
            changes[rings]++;changed++;
            if(flux[d/3][d%3]==0){
                fromZero++;
                if(rings>=4)sample.emplace("zero_to_signal",d);
            }else if(rings>=4)sample.emplace("transfer",d);
        }else if(rings>=4)sample.emplace("initially_quiet",d);
    }
    // A shortest-path listener tree per connected interior block.
    queue.clear();
    vector<Id> parent(F+1,missing),height(F+1,0);
    U64 rank=0,blocks=0,isolates=0;
    Id maxPath=0;
    for(Id a=1;a<=F;a++)if(parent[a]==missing){
        blocks++;parent[a]=0;queue.clear();queue.push_back(a);
        for(Id j=0;j<queue.size();j++){
            Id b=queue[j];
            for(Id p=begin[b];p<begin[b+1];p++){
                auto [v,d]=arcs[p];
                if(v==0||parent[v]!=missing)continue;
                parent[v]=d+1;height[v]=height[b]+1;
                queue.push_back(v);rank++;
                maxPath=max(maxPath,height[v]);
            }
        }
        if(queue.size()==1)isolates++;
    }
    check(rank+blocks==F,"Forest identity");
    save(out+"panel",parent);
    cerr<<"Interior edges "<<tested<<" forest "<<rank<<" changes "<<changed<<endl;
    ofstream distances(out+"rings.tsv");
    for(Id i=1;i<=radius+1;i++)if(hist[i])distances<<i<<' '<<hist[i]<<' '<<changes[i]<<'\n';
    // A two-face mode must cancel at every other physical face. Exclude
    // contact with the uncertainty marker, even if two unknown sides agree.
    using Pair=pair<Id,Id>;
    set<Pair> twins;
    U64 eligible=0;
    auto test=[&](Id a,Id b,Id m){
        if(b<=a||depth[b]==1)return;
        if(U64(degree(a)-m)*K[b]!=U64(degree(b)-m)*K[a])return;
        if((sig[a]-m*token(b))*K[b]!=(sig[b]-m*token(a))*K[a])return;
        map<Id,int64_t> balance;
        Id shared=0,back=0;
        for(Id p=begin[a];p<begin[a+1];p++){
            Id v=arcs[p].other;
            if(v==b)shared++;
            else balance[v]+=K[b];
        }
        for(Id p=begin[b];p<begin[b+1];p++){
            Id v=arcs[p].other;
            if(v==a)back++;
            else balance[v]-=K[a];
        }
        if(shared!=m||back!=m)return;
        for(auto [v,diff]:balance)if(diff||v==0)return;
        twins.insert({a,b});
    };
    for(Id a=1;a<=F;a++)if(depth[a]!=1 && degree(a)>0){
        eligible++;
        Id low=arcs[begin[a]].other;
        for(Id p=begin[a];p<begin[a+1];p++){
            Id b=arcs[p].other;
            if(degree(b)<degree(low))low=b;
            if(b<=a||depth[b]==1)continue;
            // Try adjacent faces. For equal areas the multiplicity follows
            // from the shorter explicit neighbour list, never assumed one.
            if(K[a]==K[b] && degree(a)!=degree(b))continue;
            Id m=0;
            for(Id t=begin[a];t<begin[a+1];t++)m+=arcs[t].other==b;
            test(a,b,m);
        }
        // Nonadjacent pairs must share every neighbour, including this one.
        for(Id p=begin[low];p<begin[low+1];p++)test(a,arcs[p].other,0);
    }
    ofstream pairs(out+"pairs.tsv");
    for(auto [a,b]:twins)pairs<<a<<' '<<b<<'\n';
    ofstream examples(out+"examples.tsv");
    for(auto &[label,d]:sample)examples<<label<<' '<<d<<'\n';
    cout<<"{\"faces_with_circulation\":"<<curls<<",\"max_corners\":"<<maxK
        <<",\"faces_no_rim_path\":"<<missingDepth<<",\"max_depth\":"<<radius
        <<",\"nonbridge_measured\":"<<tested<<",\"first_changes\":"<<changed
        <<",\"first_changes_on_zero\":"<<fromZero<<",\"blocks\":"<<blocks
        <<",\"isolates\":"<<isolates<<",\"panel_rank\":"<<rank<<",\"tree_height\":"<<maxPath
        <<",\"eligible_faces\":"<<eligible<<",\"pairs\":"<<twins.size()<<"}\n";
    return 0;
}catch(const exception &e){cerr<<e.what()<<endl;return 1;}
