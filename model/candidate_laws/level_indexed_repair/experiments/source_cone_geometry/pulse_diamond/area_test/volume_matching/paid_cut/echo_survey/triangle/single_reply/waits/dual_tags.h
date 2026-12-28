/* Each channel adds its question or answer once; native receipts copy them. */
typedef struct {
    int caller, payer, entry, ask_ready, reply_ready, ask_door, reply_door;
    int64_t ask_n, reply_n;
} Question;
static Question q[2];
static int enabled;

void mount(int channels) {
    enabled=channels;
    q[0]=(Question){.caller=312,.payer=259,.entry=4076,.ask_door=-1,.reply_door=-1};
    q[1]=(Question){.caller=444,.payer=381,.entry=4098,.ask_door=-1,.reply_door=-1};
}
static void hear(Bank *b,int v,int h,int payload) {
    for (int i=0;i<2;i++) if (enabled & (1<<i)) {
        if (v==q[i].caller && h==q[i].payer && b->debit[v]+b->credit[v]==q[i].entry)
            q[i].ask_ready=1;
        if (v==724 && (payload & (1<<(2*i)))) q[i].reply_ready=1;
    }
}
static int bits(Bank *b,int h,int k,int64_t n) {
    int value=b->mask[h];
    for (int i=0;i<2;i++) if (enabled & (1<<i)) {
        if (h==q[i].caller && k==q[i].ask_door && n==q[i].ask_n) value |= 1<<(2*i);
        if (h==724 && k==q[i].reply_door && n==q[i].reply_n) value |= 2<<(2*i);
    }
    return value;
}
static int issue(Bank *b,int h,int k) {
    int64_t n=b->sent[3*h+k]+1;
    for (int i=0;i<2;i++) if (enabled & (1<<i)) {
        if (h==q[i].caller && q[i].ask_ready && q[i].ask_door<0) {
            q[i].ask_door=k; q[i].ask_n=n;
        }
        if (h==724 && q[i].reply_ready && q[i].reply_door<0) {
            q[i].reply_door=k; q[i].reply_n=n;
        }
    }
    return bits(b,h,k,n);
}
