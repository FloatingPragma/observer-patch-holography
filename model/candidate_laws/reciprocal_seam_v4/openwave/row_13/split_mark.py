"""Read all four visits immediately after leaving a split answer, both branches kept."""

from hashlib import sha256
from pathlib import Path

import numpy as np

from . import singlet_cuts as a

s, c = a.s, a.c


def compare(data, y):
    g = c.Positive(data)
    edge = a.masks(data[0])[0]
    steps = [g.layer(row) for row in s.LAYERS]
    reports = []
    for start in range(4):
        # Four launches, then blank, yes, no blocks. Do not normalize a branch.
        blank = y @ s.probes()
        yes = blank.copy()
        yes[edge] = np.outer(g.det, g.det) @ yes[edge]
        x = np.column_stack([v.reshape(-1, 4) for v in (blank, yes, blank - yes)])
        record = []
        for i in range(4):
            j = (i + start) % 4
            assert np.max(abs(x[:, :4] - x[:, 4:8] - x[:, 8:])) < 1e-11
            fields = g.y @ abs(x) ** 2
            odds = [
                np.sum(abs(x - g.gates[k][0] @ x) ** 2, axis=0) / 4 for k in s.LAYERS[j]
            ]
            panel = np.vstack([fields, *odds])
            # Recheck against direct application of the local visit generator.
            total = np.sum(x.conj() * (g.generator(s.LAYERS[j]) @ x), axis=0)
            assert max(abs(total - fields - np.pi / 2 * sum(odds))) < 1e-10
            record.append(
                c.nanounits(
                    np.column_stack((panel[:, :4], panel[:, 4:8] + panel[:, 8:]))
                )
            )
            x = steps[j] @ x
        reports.append(record)
        y = (steps[start] @ y.reshape(-1, 2)).reshape(-1, 5, 2)
    return reports


def read(mounted=False):
    pn, yn, _ = c.mobile.lift()
    _, _, _, _, _, keep = c.basis()
    pp, yp = c.lift(np.column_stack([v for _, _, v in keep[:2]]))
    raw = Path(a.__file__).with_suffix(".json").read_bytes()
    return dict(
        **s.wiring(mounted),
        unit=s.UNIT,
        cuts_sha256=sha256(raw).hexdigest(),
        N=compare(pn, yn),
        P=compare(pp, yp),
    )


verify = s.replay("N", "P")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
