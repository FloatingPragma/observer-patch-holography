/* One common request and two sequences of two marked replies. */
typedef struct { int home, trigger, code, armed, side; int64_t ordinal; } Marker;
static Marker marker[5];
static int caller, enrolled_payer, pair_mode, train_mode;
static int64_t enrolled_entry;

/* direction = 1 enables the loop via 444 first, 2 via 564 first. */
void instrument(int h, int direction, int payer, int64_t entry) {
    pair_mode = direction >= 4 && direction <= 6;
    train_mode = direction >= 7;
    caller=h; enrolled_payer=payer; enrolled_entry=entry;
    marker[0]=(Marker){h,0,1,0,-1,-1};
    marker[1]=(Marker){444,1,2,0,-1,-1};
    marker[2]=(Marker){564,1,4,0,-1,-1};
    marker[3]=(Marker){444,4,8,0,-1,-1};
    marker[4]=(Marker){564,2,16,0,-1,-1};
    if (train_mode) {
        for (int i=0; i<5; ++i) marker[i].home=-1;
        int same_spoke = direction >= 11;
        int first = same_spoke ? 664 : 670;
        int side = same_spoke ? 2 : 1;
        int first_mute = same_spoke ? 12 : 8;
        for (int i=0; i<3; ++i)
            if (direction != first_mute+i) marker[i]=(Marker){564,0,1<<i,0,side,first+i};
        return;
    }
    if (pair_mode) {
        /* The earlier launch follows the 491 receipt; the later answers 312. */
        marker[1]=(Marker){direction==6 ? -1 : 564,0,2,0,-1,-1};
        marker[2]=(Marker){direction==5 ? -1 : 564,1,4,0,-1,-1};
        marker[3].home=marker[4].home=-1;
        return;
    }
    if (!(direction & 1)) marker[1].home=marker[4].home=-1;
    if (!(direction & 2)) marker[2].home=marker[3].home=-1;
}

static int bits(Bank *b, int h, int k, int64_t n) {
    int value=b->mask[h];
    for (int i=0; i<5; ++i)
        if (h==marker[i].home && k==marker[i].side && n==marker[i].ordinal)
            value |= marker[i].code;
    return value;
}

static int issue(Bank *b, int h, int k) {
    int64_t n=b->sent[3*h+k]+1;
    for (int i=0; i<5; ++i)
        if (h==marker[i].home && marker[i].armed && marker[i].side<0) {
            marker[i].side=k;
            marker[i].ordinal=n;
        }
    return bits(b,h,k,n);
}

static void hear(Bank *b, int v, int h, int payload) {
    if (pair_mode && v==564 && h==491 && b->credit[v]+b->debit[v]==3976)
        marker[1].armed=1;
    if (v==caller && h==enrolled_payer && b->credit[v]+b->debit[v]==enrolled_entry)
        marker[0].armed=1;
    for (int i=1; i<5; ++i)
        if (v==marker[i].home && (payload & marker[i].trigger)) marker[i].armed=1;
}
