/* Double Check on two stored signs per side. The same algorithm, generator and
 * order of draws as fast.py, so both give the same journal bit for bit.
 *
 *   cc -O2 -o settle settle.c
 *   settle LEVEL SEED [-j JOURNAL] [-p PREPARATION] [-m MAX_SWEEPS] [-s STATS] [-w PREFIX HOME,HOME,...]
 *
 * Without a preparation the memory starts empty: every stored sign is drawn.
 * A preparation file starts from a settled sphere and reverses the listed
 * signs once:   z <side> ...   reverses `agree` signs,   x <side> ...   `turn` signs.
 *
 * JOURNAL holds one entry per failed check:
 *   varint  activations since the previous entry
 *   varint  actor (corners first, then homes)
 *   byte    slot * 4 + answer * 2 + moved
 * where slot numbers the retried side among the actor's sides.
 *
 * STATS holds three unsigned 32-bit numbers per home, on that home's own count
 * of the answers it took part in: the count at the end, the count at its last
 * failed check, and the number of failed checks it took part in.
 *
 * -w writes PREFIX.<home> for each named home: every answer the home took
 * part in, in order. One entry is
 *   varint  activations since its previous entry (the run's index, no clock)
 *   byte    kind * 8 + slot * 2 + answer
 * kind 0 own check, 1 vote at one of its three corners, 2 `turn` of one of its
 * sides after a reversed vote, 3 `agree` across one of its sides after a
 * changed home. slot numbers the corner or side within the home.
 *
 * A summary is printed as JSON.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint32_t A, B, C, D;
static inline uint32_t rnd(void) {
    uint32_t t = A + B + D;
    D++;
    A = B ^ (B >> 9);
    B = C + (C << 3);
    C = ((C << 21) | (C >> 11)) + t;
    return t;
}
static void seed_rng(uint64_t s) {
    A = 0; B = (uint32_t)s; C = (uint32_t)(s >> 32); D = 1;
    for (int i = 0; i < 12; i++) rnd();
}
static inline uint32_t below(uint32_t k) { return (uint32_t)(((uint64_t)rnd() * k) >> 32); }
static inline uint32_t coin(void) { return rnd() >> 31; }

/* ---- the screen: Return Vote's oriented faces and refinement ---- */
static const int FACES[20][3] = {
    {0, 1, 2}, {0, 3, 1}, {0, 2, 4}, {0, 6, 3}, {0, 4, 6},
    {1, 5, 2}, {1, 3, 7}, {1, 7, 5}, {2, 8, 4}, {2, 5, 8},
    {3, 6, 9}, {3, 9, 7}, {4, 10, 6}, {4, 8, 10}, {5, 7, 11},
    {5, 11, 8}, {6, 10, 9}, {7, 9, 11}, {8, 11, 10}, {9, 10, 11},
};

static int cmp64(const void *p, const void *q) {
    uint64_t a = *(const uint64_t *)p, b = *(const uint64_t *)q;
    return a < b ? -1 : a > b;
}
static inline uint64_t key(int a, int b) {
    return a < b ? ((uint64_t)a << 32) | (uint32_t)b : ((uint64_t)b << 32) | (uint32_t)a;
}
static long find(const uint64_t *keys, long n, uint64_t k) {
    long lo = 0, hi = n - 1;
    while (lo <= hi) {
        long mid = (lo + hi) / 2;
        if (keys[mid] == k) return mid;
        if (keys[mid] < k) lo = mid + 1; else hi = mid - 1;
    }
    fprintf(stderr, "side not found\n");
    exit(2);
}
/* sorted distinct sides of a list of triangles */
static uint64_t *sides_of(const int *tri, long n_tri, long *n_sides) {
    uint64_t *keys = malloc(sizeof(uint64_t) * 3 * n_tri);
    for (long t = 0; t < n_tri; t++) {
        const int *v = tri + 3 * t;
        keys[3 * t] = key(v[0], v[1]);
        keys[3 * t + 1] = key(v[1], v[2]);
        keys[3 * t + 2] = key(v[2], v[0]);
    }
    qsort(keys, 3 * n_tri, sizeof(uint64_t), cmp64);
    long m = 0;
    for (long i = 0; i < 3 * n_tri; i++)
        if (m == 0 || keys[i] != keys[m - 1]) keys[m++] = keys[i];
    *n_sides = m;
    return keys;
}

static long n_homes, n_sides, n_corners;
static int *home_sides;      /* 3 per home */
static int *corner_sides;    /* 6 per corner */
static uint8_t *degree;
static int *side_ends;       /* 2 per side */
static int *side_homes;      /* 2 per side */
static int *home_corners;    /* 3 per home */
static int *corner_homes;    /* 6 per corner, in increasing home order */

static void build(int level) {
    long n_tri = 20, corners = 12;
    int *tri = malloc(sizeof(int) * 60);
    memcpy(tri, FACES, sizeof(FACES));
    for (int l = 0; l < level; l++) {
        long m;
        uint64_t *keys = sides_of(tri, n_tri, &m);
        int *next = malloc(sizeof(int) * 12 * n_tri);
        for (long t = 0; t < n_tri; t++) {
            int a = tri[3 * t], b = tri[3 * t + 1], c = tri[3 * t + 2];
            int x = (int)(corners + find(keys, m, key(a, b)));
            int y = (int)(corners + find(keys, m, key(b, c)));
            int z = (int)(corners + find(keys, m, key(c, a)));
            int kids[12] = {a, x, z, b, y, x, c, z, y, x, y, z};
            memcpy(next + 12 * t, kids, sizeof(kids));
        }
        free(tri); free(keys);
        tri = next; n_tri *= 4; corners += m;
    }
    n_homes = n_tri; n_corners = corners;
    uint64_t *keys = sides_of(tri, n_tri, &n_sides);
    home_sides = malloc(sizeof(int) * 3 * n_homes);
    side_ends = malloc(sizeof(int) * 2 * n_sides);
    side_homes = malloc(sizeof(int) * 2 * n_sides);
    corner_sides = malloc(sizeof(int) * 6 * n_corners);
    degree = calloc(n_corners, 1);
    uint8_t *filled = calloc(n_sides, 1);
    for (long e = 0; e < n_sides; e++) {
        int a = (int)(keys[e] >> 32), b = (int)(uint32_t)keys[e];
        side_ends[2 * e] = a; side_ends[2 * e + 1] = b;
        corner_sides[6 * a + degree[a]++] = (int)e;
        corner_sides[6 * b + degree[b]++] = (int)e;
    }
    home_corners = tri;
    corner_homes = malloc(sizeof(int) * 6 * n_corners);
    uint8_t *met = calloc(n_corners, 1);
    for (long h = 0; h < n_homes; h++) {
        const int *v = tri + 3 * h;
        for (int i = 0; i < 3; i++) {
            int e = (int)find(keys, n_sides, key(v[i], v[(i + 1) % 3]));
            home_sides[3 * h + i] = e;
            side_homes[2 * e + filled[e]++] = (int)h;
            corner_homes[6 * v[i] + met[v[i]]++] = (int)h;
        }
    }
    free(met); free(filled); free(keys);
}

static FILE *journal;
static uint64_t last_written;
static void put_varint(uint64_t v) {
    while (v >= 0x80) { fputc((int)(v & 0x7f) | 0x80, journal); v >>= 7; }
    fputc((int)v, journal);
}

/* ---- what each home records, on its own count of answers ---- */
static int stats_on;
static uint32_t *ticks, *last_fail, *n_fail;
static uint64_t fail_hist[160];
static int *watch_slot;          /* 0, or 1 + index into the watch files */
static FILE **watch_file;
static uint64_t *watch_last;

static inline int own_bin(uint32_t t) {       /* quarter octaves of the home's own count */
    int oct = 31 - __builtin_clz(t | 1);
    return oct < 2 ? oct : 4 * oct + (int)((t >> (oct - 2)) & 3) - 6;
}
static inline void note(int h, uint64_t index, int kind, int slot, int answer, int failed) {
    uint32_t t = ++ticks[h];
    if (failed) { last_fail[h] = t; n_fail[h]++; fail_hist[own_bin(t)]++; }
    if (watch_slot[h]) {
        int w = watch_slot[h] - 1;
        uint64_t v = index - watch_last[w];
        watch_last[w] = index;
        while (v >= 0x80) { fputc((int)(v & 0x7f) | 0x80, watch_file[w]); v >>= 7; }
        fputc((int)v, watch_file[w]);
        fputc(kind * 8 + slot * 2 + answer, watch_file[w]);
    }
}
static inline int corner_slot(int h, int a) {
    const int *v = home_corners + 3 * (long)h;
    return v[0] == a ? 0 : v[1] == a ? 1 : 2;
}
static inline int side_slot(int h, int e) {
    const int *v = home_sides + 3 * (long)h;
    return v[0] == e ? 0 : v[1] == e ? 1 : 2;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: settle LEVEL SEED [-j JOURNAL] [-p PREPARATION] [-m MAX_SWEEPS] [-s STATS] [-w PREFIX HOME,HOME,...]\n");
        return 1;
    }
    int level = atoi(argv[1]);
    uint64_t seed = strtoull(argv[2], 0, 10);
    const char *jpath = 0, *prep = 0, *spath = 0, *wprefix = 0, *wlist = 0;
    double max_sweeps = 1e18;
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "-j") && i + 1 < argc) jpath = argv[++i];
        else if (!strcmp(argv[i], "-p") && i + 1 < argc) prep = argv[++i];
        else if (!strcmp(argv[i], "-m") && i + 1 < argc) max_sweeps = atof(argv[++i]);
        else if (!strcmp(argv[i], "-s") && i + 1 < argc) spath = argv[++i];
        else if (!strcmp(argv[i], "-w") && i + 2 < argc) { wprefix = argv[++i]; wlist = argv[++i]; }
        else { fprintf(stderr, "unknown argument %s\n", argv[i]); return 1; }
    }
    build(level);
    seed_rng(seed);
    stats_on = spath || wprefix;
    int n_watch = 0;
    if (stats_on) {
        ticks = calloc(n_homes, 4); last_fail = calloc(n_homes, 4); n_fail = calloc(n_homes, 4);
        watch_slot = calloc(n_homes, sizeof(int));
        if (wprefix) {
            char *list = strdup(wlist), *save = 0;
            for (char *tok = strtok_r(list, ",", &save); tok; tok = strtok_r(0, ",", &save)) n_watch++;
            free(list);
            watch_file = malloc(sizeof(FILE *) * n_watch);
            watch_last = calloc(n_watch, 8);
            list = strdup(wlist); n_watch = 0;
            for (char *tok = strtok_r(list, ",", &save); tok; tok = strtok_r(0, ",", &save)) {
                long h = atol(tok);
                char name[1024];
                if (h < 0 || h >= n_homes) { fprintf(stderr, "no home %ld\n", h); return 1; }
                snprintf(name, sizeof name, "%s.%ld", wprefix, h);
                watch_file[n_watch] = fopen(name, "wb");
                if (!watch_file[n_watch]) { perror(name); return 1; }
                watch_slot[h] = ++n_watch;
            }
            free(list);
        }
    }
    uint8_t *x = malloc(n_sides), *z = malloc(n_sides);
    if (prep) {
        memset(x, 0, n_sides); memset(z, 0, n_sides);
        FILE *f = fopen(prep, "r");
        if (!f) { perror(prep); return 1; }
        char word[64]; uint8_t *which = 0;
        while (fscanf(f, "%63s", word) == 1) {
            if (!strcmp(word, "x")) which = x;
            else if (!strcmp(word, "z")) which = z;
            else if (which) which[atol(word)] ^= 1;
        }
        fclose(f);
    } else {
        for (long e = 0; e < n_sides; e++) x[e] = (uint8_t)coin();
        for (long e = 0; e < n_sides; e++) z[e] = (uint8_t)coin();
    }
    uint8_t *odd_c = calloc(n_corners, 1), *odd_h = calloc(n_homes, 1);
    long fc = 0, fh = 0;
    for (long a = 0; a < n_corners; a++) {
        int p = 0;
        for (int i = 0; i < degree[a]; i++) p ^= z[corner_sides[6 * a + i]];
        odd_c[a] = (uint8_t)p; fc += p;
    }
    for (long h = 0; h < n_homes; h++) {
        int p = x[home_sides[3 * h]] ^ x[home_sides[3 * h + 1]] ^ x[home_sides[3 * h + 2]];
        odd_h[h] = (uint8_t)p; fh += p;
    }
    long start_c = fc, start_h = fh;
    if (jpath) {
        journal = fopen(jpath, "wb");
        if (!journal) { perror(jpath); return 1; }
    }
    const uint32_t actors = (uint32_t)(n_corners + n_homes);
    uint64_t count = 0, events_c = 0, events_h = 0, moves_c = 0, moves_h = 0, meet_c = 0, meet_h = 0;
    /* marks: failed checks at sweeps 1, 2, 3, 4, 6, 8, 12, 16, ... */
    uint64_t mark_at[200]; long mark_c[200], mark_h[200]; int n_marks = 0;
    uint64_t next_mark = 1; int half = 0;
    const uint64_t limit = max_sweeps * (double)actors > 1.8e19 ? UINT64_MAX : (uint64_t)(max_sweeps * (double)actors);
    while ((fc || fh) && count < limit) {
        uint32_t k = below(actors);
        uint64_t index = count++;
        if (k < (uint32_t)n_corners) {
            const int *s = corner_sides + 6 * (long)k;
            const int d = degree[k];
            int failed = 0;
            for (int i = 0; i < d; i++) failed ^= z[s[i]];
            if (coin()) for (int i = 0; i < d; i++) x[s[i]] ^= 1;
            if (stats_on) {
                const int *g = corner_homes + 6 * (long)k;
                for (int i = 0; i < d; i++) note(g[i], index, 1, corner_slot(g[i], (int)k), failed, failed);
            }
            if (failed) {
                uint32_t slot = below((uint32_t)d);
                int e = s[slot];
                uint32_t answer = x[e], moved = coin();
                events_c++;
                if (stats_on)
                    for (int j = 0; j < 2; j++) {
                        int g = side_homes[2 * e + j];
                        note(g, index, 2, side_slot(g, e), (int)answer, 0);
                    }
                if (moved) {
                    z[e] ^= 1; moves_c++;
                    for (int j = 0; j < 2; j++) {
                        int a = side_ends[2 * e + j];
                        odd_c[a] ^= 1; fc += odd_c[a] ? 1 : -1;
                    }
                    if (!odd_c[side_ends[2 * e]] && !odd_c[side_ends[2 * e + 1]]) meet_c++;
                }
                if (journal) {
                    put_varint(index - last_written); last_written = index;
                    put_varint(k); fputc((int)(slot * 4 + answer * 2 + moved), journal);
                }
            }
        } else {
            const long h = (long)k - n_corners;
            const int *s = home_sides + 3 * h;
            int failed = x[s[0]] ^ x[s[1]] ^ x[s[2]];
            if (coin()) { z[s[0]] ^= 1; z[s[1]] ^= 1; z[s[2]] ^= 1; }
            if (stats_on) note((int)h, index, 0, 0, failed, failed);
            if (failed) {
                uint32_t slot = below(3);
                int e = s[slot];
                uint32_t answer = z[e], moved = coin();
                events_h++;
                if (stats_on)
                    for (int j = 0; j < 2; j++) {
                        int g = side_homes[2 * e + j];
                        note(g, index, 3, side_slot(g, e), (int)answer, 0);
                    }
                if (moved) {
                    x[e] ^= 1; moves_h++;
                    for (int j = 0; j < 2; j++) {
                        int g = side_homes[2 * e + j];
                        odd_h[g] ^= 1; fh += odd_h[g] ? 1 : -1;
                    }
                    if (!odd_h[side_homes[2 * e]] && !odd_h[side_homes[2 * e + 1]]) meet_h++;
                }
                if (journal) {
                    put_varint(index - last_written); last_written = index;
                    put_varint(k); fputc((int)(slot * 4 + answer * 2 + moved), journal);
                }
            }
        }
        if (count == next_mark * actors && n_marks < 200) {
            mark_at[n_marks] = next_mark; mark_c[n_marks] = fc; mark_h[n_marks] = fh; n_marks++;
            if (next_mark < 4) next_mark++;
            else { next_mark = half ? next_mark / 3 * 4 : next_mark / 2 * 3; half = !half; }
        }
    }
    if (journal) fclose(journal);
    for (int w = 0; w < n_watch; w++) fclose(watch_file[w]);
    if (spath) {
        FILE *f = fopen(spath, "wb");
        if (!f) { perror(spath); return 1; }
        for (long h = 0; h < n_homes; h++) {
            uint32_t row[3] = {ticks[h], last_fail[h], n_fail[h]};
            fwrite(row, 4, 3, f);
        }
        fclose(f);
    }
    printf("{\"law\": \"Double Check\", \"level\": %d, \"seed\": %llu, \"homes\": %ld, \"sides\": %ld, \"corners\": %ld,\n",
           level, (unsigned long long)seed, n_homes, n_sides, n_corners);
    printf(" \"opening\": \"%s\", \"failed_at_start_corners_homes\": [%ld, %ld],\n",
           prep ? "settled sphere with a prepared reversal" : "empty memory", start_c, start_h);
    printf(" \"settled\": %s, \"failed_at_end_corners_homes\": [%ld, %ld],\n", (fc || fh) ? "false" : "true", fc, fh);
    printf(" \"activations\": %llu, \"sweeps\": %.3f,\n", (unsigned long long)count, (double)count / actors);
    printf(" \"failed_checks_corners_homes\": [%llu, %llu], \"moves_corners_homes\": [%llu, %llu], \"meetings_corners_homes\": [%llu, %llu],\n",
           (unsigned long long)events_c, (unsigned long long)events_h, (unsigned long long)moves_c,
           (unsigned long long)moves_h, (unsigned long long)meet_c, (unsigned long long)meet_h);
    if (stats_on) {
        int top = 159;
        while (top > 0 && !fail_hist[top]) top--;
        printf(" \"failed_checks_taken_part_in_by_quarter_octave_of_own_count\": [");
        for (int i = 0; i <= top; i++) printf("%s%llu", i ? ", " : "", (unsigned long long)fail_hist[i]);
        printf("],\n");
    }
    printf(" \"failed_by_sweep\": [");
    for (int i = 0; i < n_marks; i++)
        printf("%s[%llu, %ld, %ld]", i ? ", " : "", (unsigned long long)mark_at[i], mark_c[i], mark_h[i]);
    printf("]}\n");
    return 0;
}
