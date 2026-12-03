// An independent readback of observed rows; does not import or call the simulator.
#include <algorithm>
#include <cstdint>
#include <limits>
using u8=uint8_t;
using u32=uint32_t;
using u64=uint64_t;

static unsigned status(u8 event) { return (event>>2)&3; }
static unsigned slot_color(const u8 *row, unsigned slot) {
    return (row[17]>>(2*slot))&3;
}
static unsigned load_of(unsigned level) {
    return level==0 ? 0 : (level==6 ? 2 : 1);
}
static unsigned outgoing(const u8 *r,unsigned half) {
    for(unsigned s=0;s<3;++s)
        if(status(r[(half ? 6 : 3)+s])==1) return 1;
    return half ? r[11] : load_of(r[0]);
}

extern "C" void audit(const u8 *rows, const u32 *neighbors,const u8 *reverse,
                      const u32 *selected, const u8 *published, u64 n,u64 count,
                      u64 *totals) {
    // Slots 0..2, 3..5 count unique events incident to the released core per
    // epoch. 6..9 count terminal sectors. 10..13 vote rounds (endpoint views).
    // 14..25 compare transported spin from two measured ends of both epochs,
    // restricted to the first 65536 core owners and fully released paths.
    // 26..29 count every mismatch and all cross-core endpoints.
    unsigned long long summary[32]={};
    #pragma omp parallel for reduction(+:summary) schedule(static)
    for(u64 ordinal=0;ordinal<count;++ordinal) {
        u64 i=selected ? selected[ordinal] : ordinal;
        if(i>=n) {++summary[26];continue;}
        const u8 *r=rows+18*i;
        u64 bad=0;
        if(r[0]>6 || r[1]>1 || r[16]>=4 || r[17]>=64) {++summary[26];continue;}
        unsigned material=load_of(r[0]),pending=7,colors=0;
        for(unsigned s=0;s<3;++s) colors|=1u<<slot_color(r,s);
        bad+=colors!=7;
        for(unsigned k=0;k<4;++k) {
            unsigned vote=(r[2]>>(2*k))&3,expected=3,lowest=3;
            for(unsigned s=0;s<3;++s) {
                unsigned c=slot_color(r,s);
                if((pending&(1u<<s)) && c<lowest && (k || c==r[1])) {
                    expected=s; lowest=c;
                }
            }
            bad+=vote!=expected;
            for(unsigned s=0;s<3;++s) {
                u8 event=r[3+s];
                if((event>>5)!=k) continue;
                bad+=vote!=s || (event&3)!=material || status(event)>1;
                pending &= ~(1u<<s);
                if(status(event)==1) material=1;
                ++summary[10+k];
            }
        }
        bad+=pending!=0 || material!=outgoing(r,0);
        material=r[11];
        for(unsigned k=0;k<3;++k) {
            for(unsigned s=0;s<3;++s) if(slot_color(r,s)==k) {
                u8 event=r[6+s];
                bad+=(event>>5)!=k || (event&3)!=material;
                if(status(event)==1) material=1;
            }
        }
        bad+=material!=outgoing(r,1);
        for(unsigned s=0;s<3;++s) {
            u32 j=neighbors[3*i+s];u8 rs=reverse[3*i+s];unsigned c=slot_color(r,s);
            if(j==i || j>=n || rs>=3 || c>=3) {++bad;continue;}
            const u8 *peer=rows+18*u64(j);
            bad+=neighbors[3*u64(j)+rs]!=i || slot_color(peer,rs)!=c;
            bool internal=!published || published[j];
            if(!internal) ++summary[28];
            for(unsigned epoch=0;epoch<2;++epoch) {
                u8 e=r[(epoch?6:3)+s],f=peer[(epoch?6:3)+rs];
                unsigned st=status(e),x=e&3,y=f&3;
                bool was_strict=status(r[3+s])==1;
                unsigned actual=epoch && was_strict ? 2 : unsigned((x==2 && y==0)||(x==0 && y==2));
                bad+=x>2 || y>2 || st!=actual || st!=status(f) || (e>>5)!=(f>>5);
                bad+=((e&16)!=0)!=((st!=0)==(i<j));
                bad+=((e^f)&16)==0;
                if(st<3 && (i<j || !internal)) ++summary[epoch*3+st];
                if(!epoch && (e>>5)<4) {
                    unsigned k=e>>5;
                    bad+=((peer[2]>>(2*k))&3)!=rs;
                }
                unsigned prior=c ? peer[9+3*epoch+c-1] : outgoing(peer,epoch);
                bad+=prior>2 || r[9+3*epoch+c]!=prior;
                // Follow the two physical stocks using only the public matching
                // chart. No internal pair identities or random seed enter.
                if(ordinal>=65536 || st!=1 || i>=j || !internal)continue;
                u64 ends[2]={i,j};
                bool visible=true;
                for(unsigned step=0;step<(epoch ? 3u : 6u) && visible;++step) {
                    for(auto &where:ends) {
                        const u8 *t=rows+18*where;
                        unsigned slot=0;
                        while(slot<3 && slot_color(t,slot)!=step%3)++slot;
                        if(slot==3) {visible=false;break;}
                        where=neighbors[3*where+slot];
                        if(where>=n || (published && !published[where])) {visible=false;break;}
                    }
                }
                if(!visible)continue;
                const u8 *a=rows+18*ends[0],*b=rows+18*ends[1];
                if(a[16]!=2 || b[16]!=2 || a[15]>7 || b[15]>7) {++bad;continue;}
                unsigned base=14+6*epoch;
                ++summary[base];
                for(unsigned axis=0;axis<3;++axis) {
                    unsigned v=((a[15]^b[15])>>axis)&1;
                    summary[base+1+axis]+=v;
                    bad+=v!=1;
                }
                summary[base+4]+=ends[0]!=i;
                summary[base+5]+=ends[1]!=j;
            }
        }
        bad+=r[14]!=(r[16]==0?0:r[16]==3?2:1);
        bad+=(r[16]==2 ? r[15]>7 : r[15]!=255);
        ++summary[6+r[16]];
        summary[26]+=bad;
        summary[27]+=bad!=0;
        ++summary[29];
    }
    std::copy(summary,summary+32,totals);
}
