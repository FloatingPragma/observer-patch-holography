#include "mesh.hpp"

int main(int argc,char** argv) try{
    check(argc==5,"mesh MATERIAL WORK N CENTER_ROW");
    string src=string(argv[1])+"/",out=string(argv[2])+"/";
    Id n=stoul(argv[3]), center=stoul(argv[4]);
    check(n<missing/3 && center<n,"Size out of range");
    auto core=readfile<Byte>(src+"core-mask.u8",n);
    auto peer=readfile<Id>(src+"neighbors.u32",3*n);
    auto back=readfile<Byte>(src+"reverse.u8",3*n);
    vector<Byte> enrollment(n),offers(n);
    vector<array<Byte,48>> batch(1<<16);
    ifstream rows(src+"rows.u8",ios::binary);
    for(Id start=0;start<n;start+=batch.size()){
        Id count=min<Id>(batch.size(),n-start);
        check(bool(rows.read((char*)batch.data(),48*count)),"short material file");
        for(Id j=0;j<count;j++){
            Id x=start+j;
            const auto &r=batch[j];
            offers[x]=r[7];
            if(!core[x])continue;
            check(r[47]==1,"Uncertified reporting row");
            for(Id s=0;s<3;s++){
                Id guard=r[4+s]>>4;
                check(guard==0||guard==1||guard==3,"Bad reported guard");
                if(guard!=3)enrollment[x]|=1<<s;
            }
        }
    }
    auto mate=[&](Id d){return 3*peer[d]+back[d];};
    auto seam=[&](Id d){return bool(enrollment[d/3]&(1<<(d%3)));};
    U64 reporting=0,internal=0;
    for(Id x=0;x<n;x++)if(core[x]){
        reporting++;
        for(Id d=3*x;d<3*x+3;d++){
            check(peer[d]<n && back[d]<3 && mate(mate(d))==d,"Reciprocity");
            Id t=mate(d);
            bool accepted=(offers[x]>>(d%3)&1)&&(offers[peer[d]]>>back[d]&1);
            check(accepted==seam(d),"Disagreement with enrollment");
            internal+=accepted && core[peer[d]] && x<peer[d];
        }
    }
    vector<Byte>().swap(offers);
    // 1: joined to center by a witnessed path, 2: cannot join even through
    // the exterior, 3: near a possible exit and not yet joined to the center.
    vector<Byte> component(n);
    vector<Id> q;
    q.reserve(n);
    auto flood=[&](Id seed,bool home){
        bool exits=false;
        q.clear(); q.push_back(seed);component[seed]=home?1:2;
        for(size_t h=0;h<q.size();h++){
            Id x=q[h];
            for(Id d=3*x;d<3*x+3;d++)if(seam(d)){
                Id y=peer[d];
                if(!core[y])exits=true;
                else if(!component[y]){q.push_back(y);component[y]=component[seed];}
            }
        }
        if(exits&&!home)for(Id x:q)component[x]=3;
        return exits;
    };
    check(core[center],"No center");
    bool homeExit=flood(center,true);
    U64 home=q.size(),uncertain=0,closed=0,groups=0;
    for(Id x=0;x<n;x++)if(core[x]&&!component[x]){
        bool exits=flood(x,false);
        if(exits && homeExit)uncertain+=q.size();
        else{closed+=q.size();if(exits)for(Id y:q)component[y]=2;}
        groups++;
    }
    check(reporting==home+closed+uncertain,"Component partition");
    vector<Id>().swap(q);
    cerr<<"Reporting "<<reporting<<" center "<<home<<" unresolved "<<uncertain<<endl;

    // Orbits of the native successor. No incomplete orbit gets a corner weight.
    vector<Id> face(3*n,missing);
    Id native=0,pentagons=0;
    vector<Byte> size(1);
    for(Id d=0;d<3*n;d++)if(core[d/3]&&face[d]==missing){
        Id path[6],length=0,j=d;
        while(core[j/3]&&face[j]==missing){
            check(length<6,"Long contour");
            path[length++]=j;
            j=3*peer[j]+(back[j]+1)%3;
            if(j==d)break;
        }
        bool complete=j==d;
        if(complete){
            check(length==5||length==6,"Short contour");
            size.push_back(length);native++;pentagons+=length==5;
        }
        for(Id t=0;t<length;t++)face[path[t]]=complete?native:0;
    }
    Partition merged(native+1);
    // Unknown membership can change a merge: mark both sides unresolved.
    for(Id d=0;d<3*n;d++){
        Id x=d/3,y=peer[d];
        if(!core[x]||x>=y||!core[y])continue;
        Id a=face[d],b=face[mate(d)];
        if(!seam(d)||component[x]==2)merged.join(a,b);
        else if(component[x]==3){merged.join(a,0);merged.join(b,0);}
    }
    vector<Id> ids(native+1,missing),corners(1);
    ids[merged.get(0)]=0;
    for(Id k=1;k<=native;k++){
        Id r=merged.get(k);
        if(ids[r]==missing){ids[r]=corners.size();corners.push_back(0);}
        corners[ids[r]]+=size[k];
    }
    for(Id &a:face)a=a==missing?0:ids[merged.get(a)];
    vector<int>().swap(merged.v);vector<Id>().swap(ids);vector<Byte>().swap(size);
    Id faces=corners.size()-1;
    cerr<<"Closed native faces "<<native<<" merged interior "<<faces<<endl;
    vector<Id> start(faces+2);
    U64 seams=0,blind=0,bridges=0;
    for(Id d=0;d<3*n;d++){
        Id x=d/3,y=peer[d];
        if(component[x]!=1||!seam(d)||x>=y||!core[y])continue;
        Id a=face[d],b=face[mate(d)];seams++;
        if(!a||!b)blind++;
        if(a==b){if(a)bridges++;continue;}
        start[a+1]++;start[b+1]++;
    }
    for(Id i=1;i<start.size();i++)start[i]+=start[i-1];
    vector<Id> cursor=start;
    vector<Arc> arcs(start.back());
    for(Id d=0;d<3*n;d++)if(component[d/3]==1&&seam(d)&&core[peer[d]]){
        Id a=face[d],b=face[mate(d)];
        if(a!=b)arcs[cursor[a]++]={b,d};
    }
    for(Id k=0;k<=faces;k++)check(cursor[k]==start[k+1],"Arc list");
    save(out+"start",start); save(out+"arcs",arcs);save(out+"corners",corners);
    save(out+"face",face);save(out+"component",component);
    cout<<"{\"reporting\":"<<reporting<<",\"enrolled_internal\":"<<internal
        <<",\"connected_inside\":"<<home<<",\"known_outside\":"<<closed
        <<",\"unknown_membership\":"<<uncertain<<",\"other_core_components\":"<<groups
        <<",\"native_faces\":"<<native<<",\"pentagons\":"<<pentagons<<",\"closed_merged_faces\":"<<faces
        <<",\"core_component_seams\":"<<seams<<",\"uncertified_sides_seams\":"<<blind
        <<",\"confirmed_bridges\":"<<bridges<<",\"arcs\":"<<arcs.size()<<"}\n";
    return 0;
}catch(const exception &e){cerr<<e.what()<<endl;return 1;}
