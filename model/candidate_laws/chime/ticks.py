"""Addressed local comparison counts. Independent of the analogue pointer values."""

import numpy as np


class Receipts:
    """A bit on each of three gateways acknowledges completion of one stroke."""

    def __init__(self, log):
        self.peers = np.asarray(log["neighbors"])
        self.count = np.zeros(len(self.peers), dtype=int)
        self.log = []
        self.mark = None

    def close(self):
        # Each neighbour has to supply the previous sequence number.
        if not np.all(self.count[self.peers] == self.count[:, None]):
            raise ValueError("the next local stroke lacks a neighbour's matching count")
        self.count += 1
        self.log.append(self.count.copy())

    def first(self):
        self.mark = self.count.copy()

    def packet(self):
        return dict(home_writes=np.asarray(self.log), early=self.mark, late=self.count)


def verify(packet, m, lag, n):
    rows = packet["home_writes"]
    if (
        rows.shape != (m + lag, n)
        or not np.all(rows[0] == 1)
        or not np.all(np.diff(rows, axis=0) == 1)
        or not np.array_equal(packet["early"], rows[m - 1])
        or not np.array_equal(packet["late"], rows[-1])
    ):
        raise ValueError("lost or mismatched comparison count")
    return dict(
        homes=n,
        writes_per_home=len(rows),
        early=int(packet["early"][0]),
        late=int(packet["late"][0]),
        probe_interval=lag,
    )
