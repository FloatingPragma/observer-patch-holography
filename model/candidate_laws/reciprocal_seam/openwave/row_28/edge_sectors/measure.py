"""Read centre characters from matched charges, then compare to a separate map."""

import argparse
from fractions import Fraction as Q
from functools import cache
import json
from math import ceil, floor
from pathlib import Path

from mpmath import iv

from model.candidate_laws.reciprocal_seam.openwave.row_28.charge_routes import (
    measure as routes,
)

HERE = Path(__file__).resolve().parent
CERT = (
    routes.RS.parents[2]
    / "code/P_derivation/runtime"
    / "p_interval_contraction_certificate_2026-07-14.json"
)
MODE = "thomson_structured_running_plus_gauge_width"
LOW = {2: 11, 3: 12}  # tenths
GRID = 10**8


def read(path, digest):
    assert routes.digest(path) == digest
    return json.loads(path.read_bytes())


def acquire(archive=None):
    data = read(
        routes.SCAN, "cb1401cbb4bbb299d4bc8eab77d4c59ca0be9b5ff12542f303f0de31a2512354"
    )
    panel = read(
        routes.PANEL, "7e88afd580a5c32375bbf9d45b3cea7ceadcc73d690c3cad46705da93915d0ca"
    )
    assert data["release"] == routes.RELEASE
    assert {k: data["manifests"][k] for k in panel["manifests"]} == panel["manifests"]
    if archive:
        assert routes.sample(archive) == panel
    raw = data["comparison"]["level202_panel"]
    assert routes.compare(routes.deposited(), 2026120202, routes.HOME) == raw
    return raw, panel["manifests"]


def centre_changes(links, word):
    """Only the two signed changes across each single-single booking enter."""
    selected = [(i, j, x) for i, j, x in links if i in word and j in word]
    assert len({u for i, j, _ in selected for u in (i, j)}) == 2 * len(selected)
    hits = []
    for i, j, x in selected:
        # Cross-check the booked difference against both reconstructed symbols.
        assert word[j] - word[i] == x
        weak = (word[j] != 1) != (word[i] != 1)
        assert weak == bool(x % 3)
        if x % 3:
            hits.append([i, j, x])
    return len(selected), hits


def counts(raw):
    words = []
    for reader in raw["readers"]:
        (word,) = routes.decode(
            raw["scans"]["original"][str(reader)]["outward_changes"]
        )
        words.append(dict(zip(raw["original_singles"], word, strict=True)))
    assert len(words) == 2 and words[0] == words[1]
    word = words[0]
    n, hits = centre_changes(raw["booked_inside"], word)
    m = raw["owners"]
    colour = sum(x == 1 for x in word.values())
    return dict(
        readers=raw["readers"],
        panel=m,
        singles=len(word),
        colour=colour,
        weak=len(word) - colour,
        booked_singles=n,
        changed=hits,
    )


@cache
def terms(group):
    # Integer dimensions and Casimirs with denominator 4 or 3.
    if group == 2:
        states = ((n + 1, n * (n + 2), n % 2 != 0, n >= 2, n >= 3) for n in range(121))
        den = 4
    else:
        assert group == 3
        states = (
            (
                (p + 1) * (q + 1) * (p + q + 2) // 2,
                p * p + q * q + p * q + 3 * (p + q),
                (p - q) % 3 != 0,
                p + q >= 2,
                max(p, q) >= 2,
            )
            for p in range(91)
            for q in range(91)
        )
        den = 3
    out = []
    for d, c, mark, high, pair in states:
        assert d < 10**6 and c < den * 10**5
        if c <= 80 * den:
            out.append((d, c, den, mark, high, pair))
    return out


def heat(group, t):
    """Enclose centre and higher-sector probabilities, mean log d and Casimir."""
    assert t.a >= (iv.mpf(LOW[group]) / 10).a
    # Under 10^4 omitted terms. Each numerator contribution <= 10^12 exp(-88).
    tail = iv.mpf([0, "1e-22"])
    z = marked = high = moment = energy = pair = tail
    for d, c, den, hit, outside, beyond in terms(group):
        w = d * iv.exp(-(t * c) / den)
        z += w
        if hit:
            marked += w
        if outside:
            high += w
        if beyond:
            pair += w
        moment += w * iv.ln(d)
        energy += w * c / den
    return marked / z, high / z, moment / z, energy / z, pair / z


def fraction(x):
    return iv.mpf(x.numerator) / x.denominator


@cache
def probability_at(group, idx, dps):
    # Memoize only outward bounds at the active precision.
    return heat(group, iv.mpf(idx) / GRID)[0]


def inverse(group, p):
    lo, hi = LOW[group] * (GRID // 10), 8 * GRID
    target = fraction(p)

    def higher(idx):
        prob = probability_at(group, idx, iv.dps)
        if prob.a > target.b:
            return True
        if prob.b < target.a:
            return False
        raise ArithmeticError("rate unresolved at this grid point")

    if not higher(lo) or higher(hi):
        raise ValueError("counter outside calibration branch")
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if higher(mid):
            lo = mid
        else:
            hi = mid
    return iv.mpf([lo, hi]) / GRID


def bounds(x):
    """Outward enclosure in millionths, checked by interval comparison."""
    m = 10**6
    a, b = floor(float(x.a) * m) - 1, ceil(float(x.b) * m) + 1
    assert (iv.mpf(a) / m).b < x.a and x.b < (iv.mpf(b) / m).a
    return [a, b]


def calibrate(weak, colour, error=Q(0)):
    # No area, coupling, clock, or endpoint is used in this inversion.
    total = iv.mpf(0)
    result = {}
    for group, p in ((2, weak), (3, colour)):
        start = iv.mpf(LOW[group]) / 10
        assert (
            heat(group, start)[3].b < (iv.mpf(3) / 4 if group == 2 else iv.mpf(4) / 3).a
        )
        low = inverse(group, p + error)
        high = inverse(group, p - error) if error else low
        t = iv.mpf([low.a, high.b])
        lower = heat(group, iv.mpf(high.b))[2]
        upper = heat(group, iv.mpf(low.a))[2]
        ell = iv.mpf([lower.a, upper.b])
        total += ell
        result[str(group)] = dict(
            counter=str(p),
            t=bounds(t),
            ell=bounds(ell),
            higher=bounds(heat(group, t)[1]),
            beyond_pair=bounds(heat(group, t)[4]),
        )
    return dict(rate_error=str(error), groups=result, four_ell=bounds(4 * total))


def prediction():
    """Separate comparison only. Source parameters of the declared gauge-width map."""
    record = read(
        CERT, "20ab213f836fbe95149d4b40ba57aa144038580a0acb899322f4b72d963c2ad6"
    )["modes"][MODE]

    def box(r):
        return iv.mpf([r["lo"], r["hi"]])

    p = box(record["certified_enclosure"]["P"])
    diag = record["interval_diagnostics"]
    a = box(diag["alpha_u"])
    mz = box(diag["m_z"])
    logratio = -2 * iv.pi + iv.ln(p) / 6 - iv.ln(mz)
    total = iv.mpf(0)
    out = {}
    for group, b in ((2, 1), (3, -3)):
        t = 4 * iv.pi**2 / (1 / a + b * logratio / (2 * iv.pi))
        hit, high, ell, _, beyond = heat(group, t)
        total += ell
        out[str(group)] = dict(
            counter=bounds(hit),
            higher=bounds(high),
            t=bounds(t),
            ell=bounds(ell),
            beyond_pair=bounds(beyond),
        )
    assert (4 * total - p).a <= 0 <= (4 * total - p).b
    return dict(mode=MODE, groups=out, pixel=bounds(p))


def record(archive=None):
    iv.dps = 40
    raw, manifests = acquire(archive)
    observed = counts(raw)
    n = observed["panel"]
    weak = Q(observed["weak"], n)
    colour = Q(observed["colour"], n)
    joint = Q(len(observed["changed"]), observed["booked_singles"])
    detectors = {}
    for name, a, b in (("original", weak, colour), ("during_swap", joint, joint)):
        lower = fraction(a) * iv.ln(2) + fraction(b) * iv.ln(3)
        detectors[name] = dict(
            log_dimension_floor=bounds(lower),
            exact=calibrate(a, b),
            sensitivity=calibrate(a, b, Q(1, 1000)),
        )
    return dict(
        release=routes.RELEASE,
        manifests=manifests,
        charges=observed,
        units="integer interval endpoints in millionths",
        pooled_minimum_per_centre=str(joint / 2),
        pooled_log_dimension_floor=bounds(fraction(joint / 2) * iv.ln(6)),
        detectors=detectors,
        comparison=prediction(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path)
    print(json.dumps(record(parser.parse_args().archive), indent=2))
