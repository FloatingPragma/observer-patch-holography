"""An integer-charge preserving comparison of three pairs on a hexagon."""

from dataclasses import dataclass

import numpy as np

from ......reader import Band
from ....law import charges, prices
from ..movement.preparation import field, ledger
from ..neutral import work
from ..occupation import E
from ..phase import predicted
from ..routes import geometry
from ..words import STRENGTH
from .reader import POWER


def sides(net):
    (start, _), _ = geometry(net)
    ring, = (r for r in net.loops if all(x in r for x in start))
    i = ring.index(start[0])
    ring = ring[i:]+ring[:i]
    if ring[1] != start[1]:
        ring = ring[:1]+ring[:0:-1]
    if len(ring) != 6 or ring[:3] != start:
        raise ValueError("Need the short path on its original hexagon")
    return tuple((ring[j], ring[j+1], ring[(j+2) % 6]) for j in (0, 2, 4))


@dataclass(frozen=True)
class Path:
    links: tuple
    face_lengths: tuple
    ordinary: tuple
    pair: Band
    loaded: tuple
    mutual: Band | None = None


def emission(net, final, repair, path, tick, *, mode=6, field_kernel=None):
    """Emit the diagonal phase settings before fitting or releasing either spin."""
    a, via, b = path
    loops = []
    for x, y in ((a, b), (b, a)):
        face, = (f for f in net.loops if x in f and via not in f)
        if (set(face).intersection({y, *net.neighbours[y]})
                or len(set(face).intersection(net.neighbours[x])) != 2):
            raise ValueError("Need an independent loop at each endpoint")
        loops.append(face)
    p = charges(repair.branch)[mode//2]
    h = repair.coupling
    m = np.array(STRENGTH)*abs(final[0].counter)
    trace = np.full(len(final), -m.sum())
    shifted = trace.copy()
    shifted[[a, b]] += m[mode]
    lost, zero = E[mode], 0*E[mode]
    matter = work(net, a, m, h, lost, zero)+work(net, b, m, h, zero, lost)

    def cost(face, transfer, turn):
        flux = ledger(net, path, face, transfer, turn, False)
        total, shares = field(net, flux)
        value = total-h*(shares @ (shifted if transfer else trace))
        if field_kernel is not None:
            local = prices()[flux].sum(axis=1)/2
            value -= h/2*(local @ field_kernel.share(net, local))
        return value

    route = cost(loops[0], p, 0)
    ordinary = [cost(face, 0, p) for face in loops]
    loaded = [cost(face, p, p)-route for face in loops]

    mutual = ()
    if field_kernel is not None:
        # A separate pair of empty faces joined by exactly one contact.
        from ...field_clocks.law import MATCHED, faces, profile
        if field_kernel != MATCHED:
            raise ValueError("This subtraction uses the matched field interaction")
        probe, other, _ = faces(net)

        def closed(*rings):
            e = profile(net, *((ring, p) for ring in rings))
            gf = e+e[net.neighbours].mean(axis=1)
            return e.sum()-h*(gf @ trace+e @ field_kernel.share(net, e)/2)

        mutual = (closed(probe, other)-closed(other), closed(probe))

    controls = tuple(float(tick*v) for v in (*ordinary, *loaded, *mutual))
    return tuple(map(len, loops)), float(tick*(matter+route)), controls


def calibrated(path, lengths, pair, controls):
    """Only the fixed-field controls use the diagonal protocol here."""
    if len(controls) not in (4, 6):
        raise ValueError("Missing loop comparison")
    bands = tuple(predicted(v, power=POWER) for v in controls)
    mutual = bands[4]-bands[5] if len(bands) == 6 else None
    return Path(path, lengths, bands[:2], pair, bands[2:4], mutual)


def measures(net, final, repair, path, tick, *, mode=6, field_kernel=None):
    """The pair of endpoint changes keeps the total charge and number fixed."""
    lengths, angle, controls = emission(net, final, repair, path, tick, mode=mode,
                                        field_kernel=field_kernel)
    return calibrated(path, lengths, predicted(angle, power=POWER), controls)


def material(record):
    """Use one change in the field comparison at each end, in a single clock."""
    if len(record.links) != 3 or len(set(record.links)) != 3:
        raise ValueError("Expected a two-contact path")
    if len(record.face_lengths) != 2 or any(k not in (5, 6) for k in record.face_lengths):
        raise ValueError("Expected two independent faces")
    link = [x.scale(1/n) for x, n in zip(record.ordinary, record.face_lengths, strict=True)]
    if max(x.low for x in link) > min(x.high for x in link):
        raise ValueError("The ordinary link prices disagree")
    result = record.pair-link[0]-link[1]
    for loaded, ordinary in zip(record.loaded, record.ordinary, strict=True):
        result -= (loaded-ordinary).scale(.5)
    if record.mutual is not None:
        result += record.mutual.scale(1.5)
    return result


def infer(records):
    """Use five orientations only. Index 0 is the home A on the common clock."""
    if set(records) != {(0, 1), (1, 2), (2, 0), (1, 0), (2, 1)}:
        raise ValueError("Expected five directed comparisons")
    if len({r.mutual is None for r in records.values()}) != 1:
        raise ValueError("Inconsistent loop calibration")
    homes = {}
    for (i, j), row in records.items():
        for key, x in zip((i, j), row.links[::2], strict=True):
            if homes.setdefault(key, x) != x:
                raise ValueError("Endpoint mismatch")
    if len(set(homes.values())) != 3:
        raise ValueError("Three different observers required")
    pair = {k: material(v) for k, v in records.items()}
    ab, bc, ca, ba, cb = (pair[k] for k in ((0, 1), (1, 2), (2, 0), (1, 0), (2, 1)))
    return {"homes": tuple(homes[i] for i in range(3)),
            "sums": (ab-cb+ca, ba-ca+cb, ca-ba+bc),
            "withheld_forecast": ab+bc+ca-ba-cb}


def comparison(net, final, repair, tick, *, mode=6, verbose=False, field_kernel=None):
    data = {}
    for i, path in enumerate(sides(net)):
        j = (i+1) % 3
        for src, dst, route in ((i, j, path), (j, i, path[::-1])):
            data[src, dst] = measures(net, final, repair, route, tick, mode=mode,
                                      field_kernel=field_kernel)
    hidden = data.pop((0, 2))
    answer = infer(data)
    expected = answer["withheld_forecast"]
    observed = material(hidden)
    if max(expected.low, observed.low) > min(expected.high, observed.high):
        raise ArithmeticError("The reverse route excludes the reconstruction")
    answer.update(withheld=observed, mode=mode)
    if verbose:
        answer.update(paths=list(data.values()), held_path=hidden)
    return answer
