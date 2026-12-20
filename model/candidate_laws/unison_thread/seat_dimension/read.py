"""Test exact flat 3+1 comparability from a receiver's active closing records."""

import json
from pathlib import Path

import numpy as np

from ..seat_radar.read import links, packet

HERE = Path(__file__).parent
ANCHORS = {
    "1963001": (39, [1233, 1088, 613, 1142, 763, 468]),
    "1973001": (40, [972, 1067, 460, 312, 1052, 622]),
}


def census(info, lab, label, homes, stop):
    """A close at t follows the three slots in lab[t-1]. No anchor is a query."""
    pair, orders = links(info, lab)
    masks = np.full((stop, lab.shape[1]), 255, np.uint8)
    for step in [1, -1]:
        values = np.zeros(lab.shape[1], np.uint8)
        values[homes] = 1 << np.arange(6)
        for t in range(label + 1, stop + 1) if step > 0 else range(label - 1, 0, -1):
            groups = orders[t - 1] if step > 0 else reversed(orders[t])
            for group in groups:
                i, j = pair[group].T
                values[i] = values[j] = values[i] | values[j]
            masks[t - 1] = values
    return masks


def report(key):
    info, lab, stop = packet(key)
    label, homes = ANCHORS[key]
    masks = census(info, lab, label, homes, stop)
    earlier = np.bincount(masks[: label - 1].ravel(), minlength=64)
    later = np.bincount(masks[label:].ravel(), minlength=64)
    if len(earlier) != 64 or len(later) != 64 or (earlier + later).min() == 0:
        raise ValueError("missing or invalid comparison pattern")
    witnessed = []
    for mask in range(64):
        t, h = np.argwhere(masks == mask)[0]
        witnessed.append(
            [mask, int(t + 1), int(h), int(earlier[mask]), int(later[mask])]
        )
    # For a timing control require the same answer on both adjacent local closes.
    middle = masks[1:-1]
    stable = middle[(masks[:-2] == middle) & (masks[2:] == middle)]
    return dict(
        label=label,
        homes=homes,
        stop=stop,
        columns=["mask", "query_label", "query_home", "earlier_count", "later_count"],
        witnesses=witnessed,
        only_earlier=int(np.count_nonzero(earlier)),
        only_later=int(np.count_nonzero(later)),
        three_consecutive=np.unique(stable).tolist(),
        least_count=int((earlier + later).min()),
    )


if __name__ == "__main__":
    print(json.dumps({k: report(k) for k in ANCHORS}, indent=2))
