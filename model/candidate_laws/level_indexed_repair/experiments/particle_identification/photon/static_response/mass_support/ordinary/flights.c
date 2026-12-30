/* Serial additions after ordinary clearance. With a single surplus every
   active worker issues exactly once on its visit until a collector is paid.
   The independent service and queue routines check the comparison in Python. */
#include <stdint.h>

enum { N_RECEIVERS = 4 };

int flights(int sink, const int32_t *near, int32_t *hand, int count,
            const int32_t *enrolled, int64_t *issues, uint8_t *visits,
            int32_t *lengths, int32_t *peak, const int32_t *distance) {
    for (int i = 0; i < count; ++i) {
        int u = 0;
        while (u != sink) {
            int k = 3*u + hand[u];
            hand[u] = (hand[u] + 1) % 3;
            ++issues[k];
            u = near[k];
            if (u == sink) break;
            if (++lengths[i] > 100000000) return 1;
            if (distance[u] > peak[i]) peak[i] = distance[u];
            for (int j = 0; j < N_RECEIVERS; ++j) {
                if (enrolled[j] == u) {
                    uint8_t *slot = visits + N_RECEIVERS*i + j;
                    if (*slot == UINT8_MAX) return 2;
                    ++*slot;
                }
            }
        }
    }
    return 0;
}
