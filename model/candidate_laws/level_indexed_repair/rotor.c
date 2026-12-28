/* Batched legal native hand payments. A site keeps one unit and a collector
   keeps everything. The last address is an absorbing boundary witness. */
#include <stdint.h>
#include <stdlib.h>

int settle(int n, const int *near, int *load, int *hand, int sink, int64_t *sent) {
    int *queue = malloc((size_t)n * sizeof(*queue));
    char *pending = calloc((size_t)n, sizeof(*pending));
    if (!queue || !pending) { free(queue); free(pending); return 1; }
    int first = 0, last = 0, size = 0;
    for (int h = 0; h < n - 1; h++) {
        if (h == sink || load[h] < 2) continue;
        queue[last++] = h;
        size++;
        pending[h] = 1;
    }
    while (size > 0) {
        int h = queue[first];
        first = (first + 1) % n;
        size--;
        pending[h] = 0;
        int k = load[h] - 1;
        load[h] = 1;
        for (int step = 0; step < 3; step++) {
            int port = (hand[h] + step) % 3;
            int amount = k / 3 + (step < k % 3);
            if (!amount) continue;
            int dest = near[3*h + port];
            sent[3*h + port] += amount;
            load[dest] += amount;
            if (dest == sink || dest == n - 1 || load[dest] < 2 || pending[dest]) continue;
            queue[last] = dest;
            last = (last + 1) % n;
            size++;
            pending[dest] = 1;
        }
        hand[h] = (hand[h] + k % 3) % 3;
    }
    free(queue);
    free(pending);
    return 0;
}
