"""Can an independently prepared electric comparison fund the first write?"""

from .rule import exchange, repair
from .source_check import run, threshold, PINS


def preload(f, start, donors):
    """Offer independently held upper/lower pairs at one custodian before repair.

    f is read at the incoming vacancy. Each donor is a distinct specimen,
    supplied with its own field and compensation. No donor is reused.
    """
    b = start
    final = []
    for before in donors:
        x = exchange(5, 4, before, b)
        assert x.admitted
        assert (x.term.left, x.term.right, x.term.flux) == (4, 5, before + 3)
        final.append(x.term.flux)
        b = x.reserve
    arms = repair(0, 6, f, b)
    incoming = start + f * f + sum(v * v for v in donors)
    for x in arms:
        assert x.reserve + x.term.flux**2 + sum(v * v for v in final) == incoming
    return dict(
        donors=donors,
        outgoing=final,
        available=b,
        opened=arms[0].admitted,
        terminal_levels=sorted({x.reserve for x in arms}),
    )


def matched(f):
    # Incoming donor lives on the charged branch of a separately prepared
    # pair. It gives exactly the gap through the ordinary full exchange.
    load = [f - 3] if f <= 1 else []
    return preload(f, 0, load)


def from_inward(readings):
    """Size of a sufficient independent budget. Requires absolute Gauss balance."""
    if len(readings) > 3 or sum(readings) != -3:
        raise ValueError("Need the complete outward readings of one double")
    return 9 + sum(v * v for v in readings if v < 0)


def report(mounted=False):
    rows = []
    for level in PINS:
        for edge in run(level, mounted)["strict_bridges"]:
            f = edge["inferred_f"]
            result = matched(f)
            assert result["opened"] and result["available"] == threshold(f)
            rows.append(
                dict(level=level, ends=[edge["double"], edge["vacancy"]], f=f, **result)
            )
    critical = next(r for r in rows if r["level"] == 3 and r["ends"] == [1049, 726])
    # Each independent donor has the SAME local field and releases nine.
    # No target-specific adjustment of the charge or the unit.
    f = critical["f"]
    return dict(
        bridges=rows, identical_donors=[preload(f, 0, [-3] * n) for n in range(4)]
    )
