"""A stationary internal excitation above the lowest mode of a fixed loaded link."""

from hashlib import sha256
import json
from math import acos, hypot, sin, sqrt
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from ...research.free_records.box import cli
from . import guide, one_calibration, pair, planck, staggered

ROOT = Path(__file__).parent
SLICE = ROOT.parent / "slice202"
SEED = 2026121376
EPS = pair.ERROR / 2
PAD = 1e-10


def binary(rng, p):
    return pair.sample(rng, [p, 1 - p])


def rates(bank):
    p = pair.mean(bank, (1, 0))
    return [max(0, p - EPS), min(1, p + EPS)]


def gap(first, second):
    """Recover the short-branch splitting from two sharp terminal transfers."""
    a, b = rates(first)
    c, d = rates(second)
    if a <= 0 or c <= 0 or d >= 4 * a:
        raise ValueError("Unresolved transition on the chosen branch")
    return [2 * acos(sqrt(d / (4 * a))) - PAD, 2 * acos(sqrt(c / (4 * b))) + PAD]


def interval_product(x, y):
    r = [a * b for a in x for b in y]
    return min(r), max(r)


def state_reading(rng, s, v, n):
    y = s.evolve(n, v)
    return dict(
        lower_B=binary(rng, abs(y[1]) ** 2), odd=binary(rng, abs(y[0] - y[1]) ** 2 / 2)
    )


def certify(row, sign, g, d):
    """Bound the population of the intended stationary mode from its two means."""
    o, z = rates(row["odd"]), rates(row["lower_B"])
    x = sorted(sign * (1 - 2 * p) for p in o)
    y = sorted(sign * (1 - 2 * p) for p in z)
    dot = interval_product(g, x)[0] + interval_product(d, y)[0]
    denom = hypot(g[1], d[1]) if dot >= 0 else hypot(g[0], d[0])
    return max(0, (1 + dot / denom) / 2 - PAD)


def contrast(ground, excited, g, d):
    spans = []
    for key, coefficient in (("odd", g), ("lower_B", d)):
        a, b = rates(ground[key])
        c, h = rates(excited[key])
        spans.append(interval_product([c - b, h - a], coefficient))
    return [2 * sum(x[0] for x in spans) - PAD, 2 * sum(x[1] for x in spans) + PAD]


def excess(first, odd, freq):
    """Energy of a sharp launch above the stationary minimum, using three rates."""
    a, b = rates(first)
    u, v = rates(odd)
    if a <= 0:
        raise ValueError("Unresolved sharp transfer")
    ratios = interval_product([0.5 - v, 0.5 - u], [1 / b, 1 / a])
    low, high = [(1 - x / hypot(1, x)) / 2 for x in reversed(ratios)]
    return dict(
        ratio=list(ratios),
        upper_population=[low - PAD, high + PAD],
        above_minimum=[freq[0] * low - PAD, freq[1] * high + PAD],
    )


def formation(observations, k):
    # j=1 and j=4, cancel the field per intervening link.
    (a, r), (b, t) = [
        pair.phase(o["records"][k]["signs"]) for o in (observations[0], observations[3])
    ]
    value, err = (4 * a - b) / 3, (4 * r + t) / 3
    return [value - err - PAD, value + err + PAD]


def experiment(rng, anchor, f, dependent, fit, observations):
    a, _, b = anchor["owners"]
    s = Sector(((a, b),), {a: 5, b: 0}, (f,))
    assert s.fluxes == ((f,), (f + 3,))
    assert dependent["gate_reference"] == f and not dependent["birth_first"]
    assert dependent["charge_A"] == -3 and dependent["write_AH"] == -3
    p = float(abs(s.evolve(1)[1]) ** 2)
    assert abs(p - dependent["stops"][1][2]) < 1e-12
    sharp = [binary(rng, abs(s.evolve(n)[1]) ** 2) for n in (1, 2, 17)]
    freq = gap(*sharp[:2])
    lo, hi = rates(sharp[0])
    # sin²(17 w)/sin²(w) is evaluated around the fitted midpoint.
    w = sum(freq) / 4
    dw = (freq[1] - freq[0]) / 4
    assert sin(freq[0] / 2) ** 2 > 0.49
    r = sin(17 * w) ** 2 / sin(w) ** 2
    # |(sin²(17w)/sin² w)'| ≤ 17/.49 + 1/.49² < 39.
    pred = [lo * (r - 39 * dw) - PAD, hi * (r + 39 * dw) + PAD]
    copied = binary(rng, 2 * p * (1 - p))

    # The two-mode preparation uses known apparatus settings. The reader uses
    # just the terminal probabilities and a calibration from a different path.
    _, modes = np.linalg.eigh(s.hamiltonian)
    g = fit["exchange"]
    d = [(6 * f + 9) * z / 2 for z in fit["absolute_chi"]]
    rows = []
    for n in (0, 37):
        u, v = [state_reading(rng, s, x, n) for x in modes.T]
        rows.append(
            dict(
                count=n,
                low=u,
                high=v,
                energy=contrast(u, v, g, d),
                low_fidelity_floor=certify(u, 1, g, d),
                high_fidelity_floor=certify(v, -1, g, d),
            )
        )
    # 2 (w-g) is exactly twice the low mode odd rate times the gap.
    oa, ob = rates(rows[0]["low"]["odd"])
    extra = [2 * freq[0] * oa - PAD, 2 * freq[1] * ob + PAD]
    y = s.evolve(1)
    odd = float(abs(y[0] - y[1]) ** 2 / 2)
    assert abs(odd - dependent["stops"][1][4]) < 1e-12
    odd_bank = binary(rng, odd)
    sharp_price = excess(sharp[0], odd_bank, freq)
    return dict(
        first_odd=odd_bank,
        sharp_price=sharp_price,
        field=f,
        sharp=sharp,
        copied_second=copied,
        angle=freq,
        equivalent_eV=[planck.ev(x, 1) for x in freq],
        predicted_17=pred,
        continued_triple_second=dependent["stops"][2][2],
        modes=rows,
        extra_end_price=extra,
        level1_end_price=formation(observations, -f),
    )


def read(mounted=False):
    files = [SLICE / "long_13952.json", ROOT / "staggered.json", ROOT / "pair.json"]
    raw = [p.read_bytes() for p in files]
    archive, home, links = map(json.loads, raw)
    info, _ = staggered.wiring(mounted)
    assert (
        links["source"] == info and home["manifest_sha256"] == info["manifest_sha256"]
    )
    assert links["trials"] == pair.TRIALS and home["origin"] == 40
    digest = archive["manifest_sha256"]
    assert (
        sha256(
            (SLICE / "receipts/level202-r13952/manifest.json").read_bytes()
        ).hexdigest()
        == digest
    )
    if mounted:
        assert (
            sha256((guide.MOUNT / "manifest.json").read_bytes()).hexdigest() == digest
        )
    assert archive["stops"][:3] == [0, 1, 2] and archive["columns"][2] == "lower_B"
    anchor = archive["examples"][0]
    assert anchor["footprint"] == 79044327023612 and anchor["priority"] == [34, 33]
    assert anchor["booked"] == [3, -3] and anchor["owners"] == [
        1442341204,
        1442341236,
        1442341207,
    ]
    fit = one_calibration.calibration(home["panels"]["-1"]["home"][:2])
    rng = np.random.default_rng(SEED)
    results = [
        experiment(rng, anchor, f, archive["panels"][key], fit, links["observations"])
        for f, key in zip((0, -1), anchor["panels"], strict=True)
    ]
    return dict(
        release=info["release"],
        manifest_sha256=[digest, info["manifest_sha256"]],
        sha256=[sha256(x).hexdigest() for x in raw],
        footprint=anchor["footprint"],
        owners=anchor["owners"],
        seed=SEED,
        trials=pair.TRIALS,
        binary_radius=EPS,
        counts=[1, 2, 17],
        planck_seconds=planck.PLANCK_TIME,
        results=results,
        absolute_lower_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
