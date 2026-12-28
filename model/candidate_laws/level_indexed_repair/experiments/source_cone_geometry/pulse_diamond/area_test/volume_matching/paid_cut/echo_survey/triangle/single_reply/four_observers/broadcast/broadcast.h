/* Independently mark one outgoing payment at each enrolled station. */
typedef struct {
    int home, payer, enabled, armed, side;
    int64_t entry, ordinal;
} BroadcastSource;
static BroadcastSource sources[4];

void enrol(int i, int home, int payer, int64_t entry, int enabled) {
    sources[i] = (BroadcastSource){home, payer, enabled, 0, -1, entry, -1};
}

void instrument(int unused1, int unused2, int unused3, int64_t unused4) {
    (void)unused1; (void)unused2; (void)unused3; (void)unused4;
    for (int i = 0; i < 4; i++) {
        sources[i].armed = 0;
        sources[i].side = -1;
        sources[i].ordinal = -1;
    }
}

static void hear(Bank *b, int v, int payer, int payload) {
    (void)payload;
    for (int i = 0; i < 4; i++) {
        BroadcastSource *s = &sources[i];
        if (s->enabled && v == s->home && payer == s->payer
            && b->credit[v] + b->debit[v] == s->entry)
            s->armed = 1;
    }
}

static int bits(Bank *b, int h, int side, int64_t ordinal) {
    int value = b->mask[h];
    for (int i = 0; i < 4; i++) {
        BroadcastSource *s = &sources[i];
        if (h == s->home && side == s->side && ordinal == s->ordinal)
            value |= 1 << i;
    }
    return value;
}

static int issue(Bank *b, int h, int side) {
    int64_t ordinal = b->sent[3*h + side] + 1;
    for (int i = 0; i < 4; i++) {
        BroadcastSource *s = &sources[i];
        if (h == s->home && s->armed && s->side < 0) {
            s->side = side;
            s->ordinal = ordinal;
        }
    }
    return bits(b, h, side, ordinal);
}
