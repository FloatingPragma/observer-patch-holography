/* One marked request, three separately marked answers, one caller journal. */
static int caller, enrolled_payer;
static int64_t enrolled_entry;
static const int stations[4] = {312, 444, 564, 724};
typedef struct { int enabled, side; int64_t ordinal; } Mark;
static Mark request, answers[4];

void instrument(int h, int unused, int payer, int64_t entry) {
    (void)unused;
    caller = h;
    enrolled_payer = payer;
    enrolled_entry = entry;
    request = (Mark){0, -1, -1};
    for (int i = 0; i < 4; ++i) answers[i] = request;
}

static void arm_issue(Mark *mark, int side, int64_t ordinal) {
    if (mark->enabled && mark->side < 0) {
        mark->side = side;
        mark->ordinal = ordinal;
    }
}

static int bits(Bank *b, int h, int k, int64_t n) {
    int value = b->mask[h];
    if (h == caller && request.side == k && request.ordinal == n) value |= 1;
    for (int i = 0; i < 4; ++i)
        if (stations[i] == h && answers[i].side == k && answers[i].ordinal == n)
            value |= 2 << i;
    return value;
}

static int issue(Bank *b, int h, int k) {
    int64_t n = b->sent[3*h+k]+1;
    if (h == caller) arm_issue(&request, k, n);
    for (int i = 0; i < 4; ++i)
        if (stations[i] == h && h != caller) arm_issue(&answers[i], k, n);
    return bits(b,h,k,n);
}

static void hear(Bank *b, int v, int h, int value) {
    if (v == caller && h == enrolled_payer && b->credit[v]+b->debit[v] == enrolled_entry)
        request.enabled = 1;
    if (v != caller && (value & 1))
        for (int i = 0; i < 4; ++i)
            if (stations[i] == v) answers[i].enabled = 1;
}
