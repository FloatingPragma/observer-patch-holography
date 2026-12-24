"""Distant differences and a third home's clock on the same settled sphere."""

import json
import numpy as np

from ..hinge import law
from ..hinge.screen import Screen
from ..hinge.packet_clock.field import unfold
from ..hinge.packet_clock.propagation import toggle
from ..hinge_corners.kernel import contacts
from .clocks import CENTRES, arrivals, opening
from .phase import audit, identify
from .rings import AXES, contrast, read

TURNS = (0, 2, 0, 1, 2, 0)


def detector(s, links, centre, turn):
    chart = unfold(s, centre, 13, origin=(0, 0, 0, turn))
    locate = {(x, y): h for h, (x, y, side, _, _) in chart.items() if not side}
    sites = [locate[(k * x, k * y)] for k in (2, 4, 6) for x, y in AXES]
    slots = (
        np.arange(3)[None, :] - np.array([chart[h][3] for h in sites])[:, None]
    ) % 3
    pick = np.array(sites)[:, None, None], slots[:, :, None], np.arange(3)
    peer = tuple(z[pick] for z in links)
    if min(chart[h][4] for h in peer[0].ravel()) < 3:
        raise ValueError("Receiver enters source region")
    return list(map(int, sites)), pick, peer


def survey(seed, control=False):
    s = Screen(5)
    digest = []
    (pilot,) = arrivals(s, law.opening(s, seed), 1, control, digest)
    second = int(seed == 14130258)
    op, _, _ = opening(s, pilot, second, turns=TURNS)
    if seed != 14130259:
        for i in (0, 3):
            op = toggle(s, op, CENTRES[i + second], range(3))
    links = contacts(s, False)
    stations = [detector(s, links, CENTRES[i], TURNS[i]) for i in (0, 1, 3, 4)]
    books = [[] for _ in stations]
    timers = [[], []]
    for t, b in enumerate(arrivals(s, op, 30, control, digest), 1):
        if t <= 15:
            for book, (_, local, peer) in zip(books, stations, strict=True):
                book.append([b[local], b[peer]])
        if not t % 2:
            for i, book in enumerate(timers):
                book.append(int(b[CENTRES[3 * i + 2]].sum()))
    result = []
    for i, timer in enumerate(timers):
        first, other = [
            np.stack(book).transpose(2, 1, 0, 3, 4) for book in books[2 * i : 2 * i + 2]
        ]
        signals = [contrast(p, r) for p, r in zip(first, other, strict=True)]
        channels = []
        for j in (0, 1):
            values = [(g, z[j]) for g, z in signals]
            channels.append(read([values[k : k + 6] for k in (0, 6, 12)]))
        # The third home plays no part in either pulse fit.
        audit(timer)
        _, tones, _ = identify(timer[:10])
        clock = list(map(str, tones))
        if channels[1] and channels[1]["cosines"][0] != clock[0]:
            raise ValueError("Third home clock mismatch")
        result.append(
            dict(
                receivers=[s[0] for s in stations[2 * i : 2 * i + 2]],
                clock=clock,
                channels=channels,
            )
        )
    return dict(
        seed=seed, control=control, pilot=digest[0], sha256=digest[1], groups=result
    )


if __name__ == "__main__":
    import sys

    print(json.dumps(survey(int(sys.argv[1]), "--control" in sys.argv), indent=2))
