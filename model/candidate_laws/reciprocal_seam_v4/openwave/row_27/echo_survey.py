"""Compare the two end triples using a pulse and a later local ray test."""

from fractions import Fraction as F
from functools import cache
from itertools import product, combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ..row_26 import nested_screen as n

OUT = Path(__file__).with_suffix(".json")
# Individual exchanges through the first outward visit and the first return.
LINKS = {"HI": (3, 18), "FA": (8, 22)}
GATES = 3 * n.VISITS
CORNERS = [(F(x, 16), F(y, 16)) for x, y in [(1, 0), (-1, 0), (0, 1), (0, -1)]]
ERR = F(3, 1000)


@cache
def extra():
    # Traceless Hermitian sweep harmonics Y_1,...,Y_14. Include 1/42.
    real, imag = n.powers()
    return [
        (
            42 * t - t.trace() * n.EYE.astype(object),
            42 * u - u.trace() * n.EYE.astype(object),
            42**2 * n.DEN,
        )
        for t, u in zip(real[1:28:2], imag[1:28:2], strict=True)
    ]


@cache
def columns():
    w = n.basis()[0]
    gram = w.T @ w
    inv = np.rint(360 * np.linalg.inv(gram)).astype(np.int64).astype(object)
    assert np.array_equal(inv @ gram, 360 * n.EYE)
    base, _, scale = n.preparation()
    # Column representation in a nonorthogonal basis. Restore its metric.
    return [(a @ inv, b @ inv, 360 * d) for a, b, d in [(*base, 42 * scale), *extra()]]


@cache
def actions(wide=False):
    words = n.basis()[1]
    if wide:
        # Half-overlap reflection replaces 0 by -1 and 1 by -0 (kets).
        # Add the two possible inventories to the 1,680 balanced words.
        grid = np.indices((3,) * 9).reshape(9, -1).T
        words = grid[
            ((grid == 2).sum(axis=1) == 3) & (abs((grid == 0).sum(axis=1) - 3) <= 1)
        ]
    power = 3 ** np.arange(8, -1, -1)
    codes = words @ power
    swaps = {}
    for edge in n.VISITS:
        i, j = map(n.LABELS.index, edge)
        swaps[edge] = np.searchsorted(
            codes, codes + (words[:, j] - words[:, i]) * (power[i] - power[j])
        )
    return words, swaps


@cache
def table(link, relay, stop, scan=False):
    """Pass coefficients for launch off/on and relay off/parallel/orthogonal."""
    w, words, *_ = n.basis()
    src, dst = map(n.LABELS.index, link)
    assert 0 <= relay <= stop <= 22
    cols = columns() if scan else [columns()[k] for k in (0, 1, 3)]
    out = []
    for launch, ray in product((0, 1), range(-1, 3 if scan else 2)):
        a = w * (1 - 2 * launch * (words[:, src, None] == 0))
        b = np.zeros_like(a)
        states, swaps = actions()
        for j, edge in enumerate(GATES[:stop]):
            if j == relay:
                if ray == 2:
                    states, swaps = actions(True)
                    mapped = words.copy()
                    mapped[:, dst] = np.array([1, 0, 2])[words[:, dst]]
                    power = 3 ** np.arange(8, -1, -1)
                    rows = np.searchsorted(states @ power, mapped @ power)
                    assert np.array_equal(states[rows], mapped)
                    sign = np.where(words[:, dst, None] == 2, 1, -1)
                    ar = np.zeros((len(states), 42), dtype=np.int64)
                    bi = np.zeros_like(ar)
                    ar[rows], bi[rows] = sign * a, sign * b
                    a, b = ar, bi
                else:
                    kick = 1 - 2 * (words[:, dst, None] == ray)
                    a, b = kick * a, kick * b
            a, b = a - b[swaps[edge]], b + a[swaps[edge]]
        # Each entry <=2^22 so products summed over <=4200 words fit int64.
        keep = states[:, src] == 0
        x, y = a[keep], b[keep]
        re, im = x.T @ x + y.T @ y, x.T @ y - y.T @ x
        out.append([F(int(np.sum(r * re + i * im)), d * 2**stop) for r, i, d in cols])
    # Discarding the sharp ray answer averages the idle and flipped channels.
    terms = np.array(out, dtype=object).reshape(2, -1, len(cols))
    return (terms + terms[:, :1]) / 2


def mixed(panel):
    diff = panel[1] - panel[0]
    return diff[1:] - diff[0]


@cache
def model():
    m = np.stack([mixed(table(link, *counts)) for link, counts in LINKS.items()])
    return m[:, :, 0], m[:, :, 1:] / m[:, :, 0, None]


def ratios(dial):
    _, slopes = model()
    gains = 1 + slopes @ np.array(dial, dtype=object)
    return gains[:, 0] / gains[:, 1]


def inverse(c):
    _, slopes = model()
    (a, b), (d, e) = slopes[:, 0] - np.array(c, dtype=object)[:, None] * slopes[:, 1]
    det = a * e - b * d
    return np.array([[e, -b], [-d, a]], dtype=object) / det, det


def infer(c):
    return inverse(c)[0] @ (np.array(c, dtype=object) - 1)


def bounds():
    base, slopes = model()
    low = 1 - np.max(abs(slopes), axis=2) / 16
    assert np.all(low > 0)
    ranges = [(min(xs), max(xs)) for xs in np.stack([ratios(x) for x in CORNERS]).T]
    box = [(a - ERR, b + ERR) for a, b in ranges]
    corners = [inverse(c) for c in product(*box)]
    assert all(det < 0 for _, det in corners)
    gain = max(max(abs(inv).sum(axis=1)) for inv, _ in corners)
    return dict(
        minimum_excess=float(np.min(abs(base) * low)),
        ratio_ranges=np.array(ranges, float).tolist(),
        determinant_ceiling=float(max(det for _, det in corners)),
        ratio_error=float(ERR),
        dial_error=float(gain * ERR * max(2 - low[:, 1])),
    )


@cache
def switches():
    """Check the unchanged pairs and fixed triples across each entire sweep."""
    result = []
    for a, b, d in extra():
        c0 = None
        for layer in ((), ("DG",), ("GH",), ("GI", "BC"), ("CD", "BF"), ("DE", "AB")):
            for edge in layer:
                x = n.swap(edge)
                a, b = a + x @ a @ x + b @ x - x @ b, b + x @ b @ x + x @ a - a @ x
                d *= 2
            assert all(
                n.read((a, b), n.swap(i + j)) == (0, 0)
                for i, j in combinations(n.LABELS, 2)
            )
            cycles = []
            for i, j, k in n.REGIONS:
                cycle, imag = n.read((a, b), n.swap(i + j) @ n.swap(j + k))
                assert imag == 0
                cycles.append(sp.Rational(-cycle, 2 * d))
            if c0 is None:
                c0 = cycles
            assert cycles == c0
        result.append(c0)
    return sp.Matrix(result).T


@cache
def contrasts():
    """Rows giving the differential of every normalized ratio or raw frequency."""
    raw, early, ratio = [], [], []
    for link, (relay, stop) in LINKS.items():
        late = table(link, relay, stop, True)
        raw.extend(late[:, :, 1:].reshape(8, -1))
        # Only the launch with no relay needs computing at the preceding contact.
        early.append(table(link, stop - 8, stop - 8, True)[1, 0, 1:])
        a, b = mixed(late)[:2]
        ratio.append(a[1:] / a[0] - b[1:] / b[0])
    return sp.Matrix(ratio), sp.Matrix(raw), sp.Matrix(early)


def blind():
    ratio, raw, early = contrasts()
    switch = switches()
    studies = {}
    for name, a in (
        ("ratios", ratio[:, :4]),
        ("last", raw[:, :12]),
        ("through_return", raw.col_join(early)),
    ):
        b = switch[:, : a.cols]
        kernel = sp.Matrix.hstack(*a.nullspace())
        assert kernel.cols == 2 and (b * kernel).det() != 0
        choices = []
        for v in kernel.columnspace():
            v /= sum(map(abs, v))
            assert not any(a * v)
            delta = b * v / 8
            choices.append(
                dict(drive=list(map(str, v)), switch_delta=list(map(float, delta)))
            )
        studies[name] = dict(harmonics=a.cols, rank=a.rank(), invisible=choices)
    return studies


def report():
    n.reg.verify(json.loads(n.reg.OUT.read_bytes()))
    arms = json.loads(n.OUT.with_name("matched_sources.json").read_bytes())
    assert arms["manifest_sha256"] == n.reg.DIGEST
    panels = {}
    for link, counts in LINKS.items():
        data = table(link, *counts)
        panels[link] = dict(
            off_on_by_off_parallel_orthogonal=data[:, :, 0].astype(float).tolist(),
            mixed_reference=mixed(data)[:, 0].astype(float).tolist(),
            mixed_slopes=mixed(data)[:, 1:].tolist(),
            prelaunch_control=mixed(table(link, 0, counts[1] - 8))[:, 0]
            .astype(float)
            .tolist(),
        )
    trials = {}
    for key, trial in arms["trials"].items():
        d = np.array(list(map(F, trial["Y1_Y3"])), dtype=object) / 16
        obs = [ratios(-d), ratios(d)]
        trials[key] = np.array(obs, float).tolist()
    return dict(
        manifest_sha256=n.reg.DIGEST,
        panels=panels,
        relative_ratios_low_high=trials,
        bounds=bounds(),
        controls=blind(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str, allow_nan=False))
