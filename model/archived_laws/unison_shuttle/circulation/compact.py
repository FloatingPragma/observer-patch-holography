"""A phase test that leaves all closing feedback in the conditioning set."""

import json

import numpy as np

from ..balance import work
from ..rest import one
from ...unison_loom import balance
from . import sources, volume

HERE = volume.HERE
REPEAT = "d6c008d7a9ad4bdb108312bb9aa0ecf3d83973d9c9ceca20848bc6f769b3270d"
LIMIT = np.sqrt(2 * np.log(2 * 430 / 0.01))


def pairs(info, tape):
    _, f, _ = work.currents(info, tape)
    D = balance.design(info)[0]
    C = balance.loops(info, D)
    b = tape["rate"][:, :, 2] + 1j * tape["rate"][:, :, 3]
    prod = b[1:] * b[:-1].conj()
    c = tape["close"][:-1] @ C
    o = ((tape["lo"][1:] + tape["hi"][1:]) / 2) @ C
    j = f[:-1] @ C

    def score(weight, turn):
        return (weight * (prod * np.exp(1j * turn / 6)).imag).sum(1)

    selector = np.sin(c / 6)

    def lag(x):
        return np.vstack([np.zeros_like(x[:1]), x[:-1]])

    return dict(
        nominal=score(selector, o),
        zero=score(selector, 0),
        reverse=score(selector, -o),
        late=score(np.sin((c - lag(c)) / 6), lag(o)),
        omit=score(j, o - j),
    )


def combine(rows):
    out = {}
    for name in rows[0]:
        z = []
        for parity in (0, 1):
            values = np.concatenate([v[name][parity::2] for v in rows])
            length = np.linalg.norm(values)
            z.append(0.0 if length == 0 else values.sum() / length)
        out[name] = z
    return out


def run():
    groups = {}
    for name, root, pin in [
        ("L1", HERE / "fresh", sources.FRESH),
        ("L2", HERE.parent / "repeat" / "sample", REPEAT),
    ]:
        if volume.records.booking.digest(root / "manifest.json") != pin:
            raise ValueError("changed archive")
        entries = json.loads((root / "manifest.json").read_bytes())["cases"]
        groups[name] = {k: pairs(*volume.inbox(k, r, root)) for k, r in entries.items()}
    reports = {k: combine([p]) for panel in groups.values() for k, p in panel.items()}
    reports[one.KEY] = combine([pairs(*one.load(one.KEY, 0)[:2])])
    external = {k: combine(list(panel.values())) for k, panel in groups.items()}
    assert len(reports) == 41
    return dict(limit=LIMIT, cases=reports, external=external)


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
