/* One passive byte per mounted channel per ticket. No value enters service. */
typedef struct {
    int home[2], payer, armed, door[2], next[2];
    int64_t entry;
    int answer;
} Line;

static Line lines[12];
static int width, stop, paired;
static uint8_t *heard, *offered, *logbook, *waiting;

void mount(uint8_t *last, uint8_t *out, uint8_t *log, uint8_t *waits, int until, int mode) {
    heard = last;
    offered = out;
    logbook = log;
    paired = mode;
    waiting = waits;
    stop = until;
    width = 0;
}

void instrument(int h, int k, int from, int64_t entry) {
    if (width >= 12) abort();
    lines[width++] = (Line){{h,k}, from, 0, {-1,-1}, {1,2}, entry, 0};
}

static int issue(Bank *b, int h, int k) {
    int64_t pos = b->start[h] + b->credit[h] + b->debit[h];
    if (pos >= b->start[h+1]) return b->mask[h]; /* append reports overflow */
    for (int j=0; j<width; ++j) {
        Line *p = lines+j;
        int tag = heard[h*width+j];
        if (paired == 2 && (tag & 1)) tag ^= waiting[h*width+j] << 6;
        int i = h == p->home[1];
        if (h == p->home[i]) {
            int n = p->next[i];
            if (n < stop && (n == 1 ? p->armed : (tag & 63) == n-1) &&
                (p->door[i] == -1 || k == p->door[i])) {
                p->door[i] = k;
                tag = n | (paired && i ? p->answer : 0);
                p->next[i] += 2;
            }
        }
        logbook[pos*width+j] = tag;
        offered[(3*h+k)*width+j] = tag;
    }
    return b->mask[h];
}

static int bits(Bank *b, int h, int k, int64_t n) {
    (void)k;
    (void)n;
    return b->mask[h];
}

static void hear(Bank *b, int v, int h, int payload) {
    (void)payload;
    int64_t entry = b->credit[v] + b->debit[v];
    /* Every working neighbour has one door and at most one offer per visit. */
    int k = 0;
    while (k < 3 && b->near[3*h+k] != v) ++k;
    if (k == 3) abort();
    for (int j=0; j<width; ++j) {
        Line *p = lines+j;
        if (v == p->home[0] &&
            (paired ? b->credit[v] == p->entry : h == p->payer && entry == p->entry))
            p->armed = 1;
        uint8_t tag = offered[(3*h+k)*width+j];
        logbook[(b->start[v]+entry-1)*width+j] = tag;
        uint8_t *last = heard + v*width+j;
        int n = tag & 63;
        if (n > (*last & 63)) {
            *last = tag;
            waiting[v*width+j] = 0;
            /* On a new request save the raw answer, then prepare the
               zero-wait copy for forwarding. Replies travel unchanged. */
            if (paired && (n & 1)) {
                if (v == p->home[1]) p->answer = tag & 192;
                int a = tag >> 7, c = (tag >> 6) & 1;
                *last = n | ((a ^ c) << 7) | (a << 6);
            }
        } else if (*last) {
            /* Each later receipt advances the local wait by one. */
            if (!paired) *last ^= 128;
            else if (paired == 2) waiting[v*width+j] = (waiting[v*width+j]+1) % 4;
            else if (*last & 1) *last ^= 64;
        }
    }
}
