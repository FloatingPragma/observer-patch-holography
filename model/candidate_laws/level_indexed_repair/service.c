/* Level Indexed Repair, v0.1. Each half-service consists of independent
   sends followed by independent receivers. No issue order reaches a clock. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    const int32_t *near, *priority;
    const int64_t *start;
    int32_t *stock, *hand;
    int64_t *sent, *credit, *debit;
    uint8_t *tape, *mask;
    int64_t *page, *offer, *ack, *known, *front, *direct, *progress, *first;
} Bank;

/* One append-only word per local event. Low bits distinguish the three
   outgoing sides from the three incoming slots. High bits are the source
   labels carried by the packet. start is an allocation guard only. */
static int append(Bank *b, int h, int opcode, int labels) {
    int64_t i = b->start[h] + b->debit[h] + b->credit[h];
    if (i >= b->start[h + 1]) return 1;
    b->tape[i] = (uint8_t)(8*labels + opcode);
    return 0;
}

static int pair(int bits) {
    static const int groups[] = {3,5,9,17,6,10,18,12,20,24};
    for (int i=0; i<10; i++) if (bits==groups[i]) return i;
    return -1;
}

static int take(Bank *b, int bea, int width, int h, int v, int r) {
    if (append(b,v,3+r,b->mask[h])) return 2;
    b->stock[v]++;
    int64_t j = ++b->credit[v];
    int64_t *in=b->page+10*v, *out=b->page+10*h;
    int joined=b->mask[v] | b->mask[h];
    if (joined!=b->mask[v]) {
        int k=pair(joined);
        if (k>=0) {
            if (in[k]) return 3;
            in[k]=(j<<32) | (v+1);
        }
        b->mask[v]=(uint8_t)joined;
    }
    for (int k=0; k<10; k++) if (!in[k]) in[k]=out[k];
    for (int i=0; i<2; i++) {
        int64_t stamp=b->known[2*h+i];
        if (stamp>b->known[2*v+i]) b->known[2*v+i]=stamp;
    }
    if (v!=0 && v!=bea) return 0;
    int side=(v==bea), other=1-side;
    if (j>width) return 4;
    b->known[2*v+side]=j;
    b->front[side*width+j-1]=b->known[2*v+other];
    if (h!=(side ? 0 : bea)) return 0;

    /* Keep the last directly delivered mark and the prefix confirmed
       by its return. Snapshot the same two counters at Ada credit 200. */
    /* The direct frame also carries the first paid door observed locally
       and a copy of the peer's last such report. Zero means unavailable. */
    b->first[side]=1+(b->hand[h]+3-b->debit[h]%3)%3;
    b->first[2+side]=b->first[other];
    b->direct[other]=b->credit[h];
    b->direct[2+side]=b->direct[side];
    if (b->credit[0]<200 || (v==0 && j==200)) {
        b->direct[4+side]=b->direct[side];
    }
    for (int k=0; k<10; k++) {
        if (side) b->offer[k]=out[k];
        else if (!b->ack[k] && b->offer[k] && b->offer[k]==in[k]) b->ack[k]=j;
    }
    return 0;
}

/* At most one transfer per physical door in a visit. An empty slot is
   computational bookkeeping, never a receipt. Progress is resumable at
   every committed half. limit < 0 means continue to quiescence. */
int advance(Bank *b, int sink, int bea, int width, int reverse, int64_t limit) {
    uint8_t *issued=calloc((size_t)sink,1);
    if (!issued) return 5;
    int err=0;
    while (b->progress[1]<2 && limit!=0) {
        int lane=(int)(b->progress[0]%2);
        int paid=0;
        for (int t=lane;t<sink;t+=2) {
            int h=reverse ? sink-2-(t-lane)+lane : t;
            issued[h]=0;
            int count=b->stock[h]-1;
            if (count>3) count=3;
            for (int i=0;i<count;i++) {
                int k=b->hand[h], v=b->near[3*h+k];
                if (append(b,h,k,b->mask[h])) {err=6; goto done;}
                b->stock[h]--; b->hand[h]=(k+1)%3;
                b->sent[3*h+k]++; b->debit[h]++; paid++;
                if (v==sink) b->stock[v]++;
                else issued[h]|=(uint8_t)(1<<k);
            }
        }
        if (paid) for (int t=1-lane;t<sink;t+=2) {
            int v=reverse ? sink-2-(t-(1-lane))+(1-lane) : t;
            for (int r=0;r<3;r++) {
                int h=b->priority[3*v+r];
                if (h<0) continue;
                if (!issued[h]) continue;
                for (int k=0;k<3;k++) {
                    if ((issued[h] & (1<<k)) && b->near[3*h+k]==v) {
                        err=take(b,bea,width,h,v,r);
                        if (err) goto done;
                    }
                }
            }
        }
        b->progress[0]++;
        b->progress[1]=paid ? 0 : b->progress[1]+1;
        if (limit>0) limit--;
    }
done:
    free(issued);
    return err;
}

/* Replay service permissions produced by a mounted device. A negative
   register -(h+1) is a grant followed by its size. As in ordinary service,
   only an actual payment writes a contact or turns a hand. */
int mounted(Bank *b, int sink, int bea, int width, const int32_t *actions, int size) {
    for (int t=0; t<size; t++) {
        int h=actions[t];
        if (h<0) {
            if (h < -sink || ++t>=size || actions[t]<=0) return 7;
            h=-h-1;
            if (b->stock[h]>INT32_MAX-actions[t]) return 7;
            b->stock[h]+=actions[t];
            continue;
        }
        if (h>=sink || b->stock[h]<=1) return 8;
        int k=b->hand[h], v=b->near[3*h+k];
        if (append(b,h,k,b->mask[h])) return 9;
        b->stock[h]--; b->hand[h]=(k+1)%3;
        b->sent[3*h+k]++; b->debit[h]++;
        if (v==sink) { b->stock[v]++; continue; }
        int r=0;
        while (r<3 && b->priority[3*v+r]!=h) r++;
        if (r==3) return 10;
        int err=take(b,bea,width,h,v,r);
        if (err) return err;
    }
    return 0;
}
