/* Only the enrolled sender's local issue can add either bit to a packet.
   Receiving the packet is the reference service's ordinary persistent copy. */
static int caller, peer, enrolled_payer;
static int64_t enrolled_entry;
static int can_ask, can_reply, ask_side, reply_side;
static int64_t ask_ordinal, reply_ordinal;

void instrument(int h, int k, int payer, int64_t entry) {
    caller=h; peer=k; enrolled_payer=payer; enrolled_entry=entry;
    can_ask=can_reply=0;
    ask_side=reply_side=-1;
    ask_ordinal=reply_ordinal=-1;
}

static int bits(Bank *b, int h, int k, int64_t n) {
    int labels=b->mask[h];
    if (h==caller && k==ask_side && n==ask_ordinal) labels |= 1;
    if (h==peer && k==reply_side && n==reply_ordinal) labels |= 2;
    return labels;
}

static int issue(Bank *b, int h, int k) {
    int64_t n=b->sent[3*h+k]+1;
    if (h==caller && can_ask && ask_side<0) {
        ask_side=k; ask_ordinal=n;
    }
    if (h==peer && can_reply && reply_side<0) {
        reply_side=k; reply_ordinal=n;
    }
    return bits(b,h,k,n);
}

static void hear(Bank *b, int v, int h, int payload) {
    if (v==caller && h==enrolled_payer &&
        b->credit[v]+b->debit[v]==enrolled_entry) can_ask=1;
    if (v==peer && (payload & 1)) can_reply=1;
}
