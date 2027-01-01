/* Order only the dependencies of paid reports. Row starts are zero-credit
   sentinels. No ordering between independent receipts enters a reading. */
#include <stdint.h>
#include <stdlib.h>

int arrange(int n, const int32_t *start, const int32_t *issuer, int32_t *order) {
    int32_t *last = calloc(n, sizeof *last);
    uint8_t *done = calloc(start[n], 1);
    if (!last || !done) { free(last); free(done); return -1; }
    for (int u=0; u<n; ++u) done[last[u]=start[u]] = 1;
    int used=0, before;
    do {
        before=used;
        for (int u=0; u<n; ++u) {
            int j=last[u]+1;
            while (j < start[u+1] && done[issuer[j]]) {
                order[used++]=j;
                done[j++]=1;
            }
            last[u]=j-1;
        }
    } while (used>before);
    free(last);
    free(done);
    return used;
}

void mark(int n, const int32_t *issuer, const int32_t *order,
          int lo, int hi, int32_t *labels) {
    for (int i=0; i<n; ++i) {
        int j=order[i], a=labels[j-1], b=labels[issuer[j]];
        labels[j]=(lo<j && j<hi) ? j-lo : (a>b ? a : b);
    }
}
