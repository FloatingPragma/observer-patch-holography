"""Validate the three-slot native preparation used by both bounded transports."""

import numpy as np


def enrolled_preparation(peers, loads):
    """Return the slot table, sharp loads and active (slot, peer) pairs in native order."""
    peers = np.asarray(peers)
    if peers.ndim != 2 or peers.shape[1] != 3 or peers.dtype.kind not in "iu":
        raise ValueError("expected three integer slots per owner")
    owners = len(peers)
    if np.any(peers < -1) or np.any(peers >= owners):
        raise ValueError("invalid gateway address")
    loads = np.asarray(loads)
    if loads.shape != (owners,) or loads.dtype.kind not in "iu" or np.any((loads < 0) | (loads > 2)):
        raise ValueError("expected one sharp load 0, 1 or 2 per owner")

    edges = [
        [(slot, int(peer)) for slot, peer in enumerate(row) if peer >= 0]
        for row in peers
    ]
    for owner, row in enumerate(edges):
        neighbors = {peer for _, peer in row}
        if owner in neighbors or len(neighbors) != len(row):
            raise ValueError("expected distinct remote gateway addresses")
        if any(owner not in peers[peer] for peer in neighbors):
            raise ValueError("enrolled gateways must be reciprocal")
    return peers, loads, edges
