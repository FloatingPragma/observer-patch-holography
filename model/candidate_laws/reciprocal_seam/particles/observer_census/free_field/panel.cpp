// A second pass, visiting native endpoints and tree paths in place of dual arcs.
#include "mesh.hpp"

int main(int argc,char**argv) try{
    check(argc==5,"panel MATERIAL WORK N F");
    string src=string(argv[1])+"/",out=string(argv[2])+"/";
    Id n=stoul(argv[3]),F=stoul(argv[4]);
    auto peer=readfile<Id>(src+"neighbors.u32",3*n);
    auto back=readfile<Byte>(src+"reverse.u8",3*n);
    auto flux=readfile<array<int8_t,8>>(src+"electric.i8",n);
    auto comp=readfile<Byte>(out+"component",n);
    auto face=readfile<Id>(out+"face",3*n);
    auto par=readfile<Id>(out+"panel",F+1);
    auto K=readfile<Id>(out+"corners",F+1);
    auto dep=readfile<Id>(out+"depth",F+1);
    auto turn=readfile<int>(out+"curl",F+1);
    auto mate=[&](Id d){return 3*peer[d]+back[d];};
    vector<Id> root(F+1),path;
    vector<int> checkTurn(F+1);
    U64 listeners=0,roots=0;
    for(Id i=1;i<=F;i++)if(!root[i]){
        Id a=i;path.clear();
        while(!root[a]){
            if(!par[a]){root[a]=a;roots++;break;}
            check(par[a]<=3*n,"Parent index");
            Id d=par[a]-1;
            check(comp[d/3]==1 && flux[d/3][d%3]!=-128 && face[mate(d)]==a,"Parent contact");
            path.push_back(a);
            a=face[d];
            check(a>0 && path.size()<=F,"Invalid path");
        }
        listeners+=path.size();
        for(Id v:path)root[v]=root[a];
    }
    U64 aligned=0,changed=0,quiet=0,bridges=0,unresolved=0;
    vector<Id> pred(F+1);
    for(Id d=0;d<3*n;d++){
        if(comp[d/3]!=1 || comp[peer[d]]!=1 || flux[d/3][d%3]==-128)continue;
        Id t=mate(d);
        if(t<d)continue;
        int e=flux[d/3][d%3];
        check(e==-flux[t/3][t%3],"Endpoint signs");
        Id a=face[d],b=face[t];
        if(a)checkTurn[a]+=e;
        if(b)checkTurn[b]-=e;
        if(a!=b){
            check(dep[a]<=dep[b]+1 && dep[b]<=dep[a]+1,"Nonlocal depth");
            if(dep[a]<dep[b])pred[b]++;
            if(dep[b]<dep[a])pred[a]++;
        }
        if(!a||!b){unresolved++;continue;}
        if(a==b){bridges++;continue;}
        check(root[a]==root[b],"Missing listener");
        aligned++;
        if(int64_t(turn[a])*K[b]!=int64_t(turn[b])*K[a]){changed++;quiet+=!e;}
    }
    for(Id i=1;i<=F;i++){
        check(pred[i] && dep[i],"Depth has no predecessor");
        check(checkTurn[i]==turn[i],"Circulation");
    }
    cout<<"{\"listeners\":"<<listeners<<",\"roots\":"<<roots<<",\"aligned\":"<<aligned
        <<",\"changed\":"<<changed<<",\"from_zero\":"<<quiet<<",\"bridges\":"<<bridges
        <<",\"unresolved\":"<<unresolved<<"}\n";
    return 0;
}catch(const exception &e){cerr<<e.what()<<endl;return 1;}
