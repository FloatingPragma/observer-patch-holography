"""Open the registered price and pulse records after fitting the short taps."""

import numpy as np

from ......dynamics import Sector
from ......openwave.row_23 import source_meter, star_lines
from ...read import intersects
from .. import bench
from ..points import SEED, SPIN_SEED, emitter, pulse, reader as spots, star


def registered():
    """Generator on each separate live matching, never the overlapping sum."""
    for f in (-1, 0):
        yield "1950", source_meter.contact(f)
    names, _ = star_lines.registration()
    d, g, left, right = (names[i] for i in "DGHI")
    sector = Sector([(right, g), (d, g), (left, g)],
                    {d: 5, left: 1, g: 2, right: 3}, [1, -3, 1])
    for layer in sector.layers:
        yield "D", sector._generator(layer)


def sharp(h):
    """Spectral variance and fourth moment for each sharp source with a resolved swap."""
    eigen, axes = np.linalg.eigh(h)
    for i, row in enumerate(h):
        links = abs(np.delete(row, i))
        if not links.any():
            continue
        p = abs(axes[i])**2
        w = eigen-p @ eigen
        var = p @ w**2
        yield (np.count_nonzero(links), var/max(links)**2, (p @ w**4)/var**2)


def native():
    result = {}
    for location, h in registered():
        rows = list(sharp(h))
        result.setdefault(location, []).append(dict(
            launches=len(rows), contacts=sorted(set(n for n, _, _ in rows)),
            max_error=max(abs(ratio-n) for n, ratio, _ in rows)))
    return result


def direct():
    """Reuse the reserved ordinary point launches in their original draw order."""
    rng = np.random.default_rng(SEED)
    spins = np.random.default_rng(SPIN_SEED)
    array = bench.Array()
    for bank, side in (("L", 1), ("R", -1)):
        data = emitter.sample(array, "common", side, rng, spins)
        bench.survey(array, rng)
        found, _ = spots.peaks(data)
        yield bank, spots.line(found, spots.ZERO).work


def exchange(report):
    """Necessary common interval on the positive colour branch."""
    terms = [*(4*np.asarray(report["near"])), *(2*np.asarray(report["far"])),
             *(4*np.asarray(report["even"]))]
    for velocity in report["speed"]:
        if velocity[0] > .5 or velocity[1] < 0:
            return None
        terms.append(np.arcsin(np.clip(2*np.asarray(velocity), 0, 1))+[-1e-12, 1e-12])
    return [max(x for x, _ in terms), min(y for _, y in terms)] if intersects(*terms) else None


def audit(panels):
    point = dict(direct())
    pulses = [pulse.pinned()["exchange"], star.report()["unit"]["exchange"]]
    rates = {}
    for name, panel in panels.items():
        terms = [exchange(entry["report"]) for entry in panel.values()]
        rates[name] = dict(inferred=terms, common=bool(
            all(x is not None for x in terms) and intersects(*terms, *pulses)))
    checks = {bank: bool(intersects(panels["ordinary"][bank]["report"][key], point[bank]))
              for bank, key in (("L", "add"), ("R", "remove"))}
    return dict(pulses=pulses, exchange=rates, reserved=point, overlap=checks, native=native())
