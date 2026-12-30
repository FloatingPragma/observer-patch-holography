/* Exercise the reference rotor.c settlement once for every separate launch.
   The survey chart includes every recipient of a working door. A vacancy
   catches a single surplus and can therefore never visit an unlisted door. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

int settle(int n, const int *near, int *load, int *hand, int sink, int64_t *sent);

int campaign(int n, int dose, const int *near, const int *residents,
             int *hand, int source, int target, unsigned char *destinations,
             int64_t *totals, int *first, int *twelfth) {
    int *load = malloc((size_t)n * sizeof(*load));
    int *before = malloc((size_t)n * sizeof(*before));
    int hits = 0;
    if (!load || !before) { free(load); free(before); return -1; }
    for (int shot = 0; shot < dose; shot++) {
        memcpy(load, residents, (size_t)n * sizeof(*load));
        memcpy(before, hand, (size_t)n * sizeof(*before));
        load[source]++;
        if (settle(n, near, load, hand, n - 1, totals)) { hits = -2; break; }
        int stop = 0;
        while (stop < n && load[stop] == residents[stop]) stop++;
        if (stop >= n - 1 || residents[stop] || load[stop] != 1) { hits = -3; break; }
        destinations[shot] = (unsigned char)stop;
        if (stop == target) {
            hits++;
            if (hits == 1) memcpy(first, before, (size_t)n * sizeof(*first));
            if (hits == 12) memcpy(twelfth, before, (size_t)n * sizeof(*twelfth));
        }
    }
    free(load);
    free(before);
    return hits;
}
