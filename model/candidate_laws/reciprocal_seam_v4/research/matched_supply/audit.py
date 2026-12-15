"""Audit the scope of the substitution and discriminate missing supplies and signs."""

import numpy as np

from ..open_guide import wires
from . import forecast
from .machine import Machine
from .receivers import Run


def transfer(size, f, offers=1):
    """Compare every generator entry on the common physical stock domain."""
    stock = [Machine(size, j, f, offers) for j in range(offers+1)]
    report = stock[0].resource()
    report["moves"] = sum(x.moves for x in stock)
    report["words"] = sum(len(x.book.words) for x in stock)
    report["residual"] = float(max(abs(x.generator(0)-x.book.generator(f)).max() for x in stock))
    # Every square from zero to the required maximum occurs on some word.
    for e, length in enumerate(report["lengths"]):
        reached = {p for x in stock for p in x.spine[e].positions.tolist()}
        if reached != set(range(length+1)):
            raise ValueError("A shorter electric ladder may suffice")
    injections = 0
    for a, b in zip(stock, stock[1:]):
        x, y = a.spine[0], b.spine[0]
        if x.rail.move(a.book.added, 3*a.book.added, 3*b.book.added) != b.book.added:
            raise ValueError("The donor has no matching path")
        free = a.book.occupied[:, 0] == 0
        target = b.book.labels[a.book.words[free]+1]
        for old, new in zip(a.spine[1:]+a.tips, b.spine[1:]+b.tips, strict=True):
            if np.any(old.positions[free] != new.positions[target]):
                raise ValueError("Insertion writes a remote rail")
        injections += len(target)
    report["injections"] = injections
    report["numerical"] = int(wires.capacities(size, offers).sum())
    report.update(size=size, offers=offers, field=f)
    return report


def controls(f):
    def reads(mask=0, **kw):
        return Run(Machine(forecast.N, 1, f, **kw), mask).rates(forecast.TICKS)

    main = reads()
    comparisons = dict(unsigned=reads(graded=False), absent=reads(unplug=1),
                       just_b=reads(10), just_a=reads(21), complete=reads(31))
    results = {}
    for key, changed in comparisons.items():
        gap = abs(main-changed)
        t, i = np.unravel_index(gap.argmax(), gap.shape)
        results[key] = dict(tick=forecast.TICKS[t], seat=int(i), original=float(main[t, i]),
                            altered=float(changed[t, i]), difference=float(gap[t, i]))
    return results
