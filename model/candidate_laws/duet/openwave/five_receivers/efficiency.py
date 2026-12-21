"""Which rates are identifiable if some detector reports are lost?"""

import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.openwave.five_receivers import clock, measure
from model.candidate_laws.duet.receipts import same

RECEIPT = Path(__file__).with_suffix(".json")


def rates(z, y, n):
    """Independent positive gains by answer and row. No detector calibration."""
    norms = np.linalg.norm(z, axis=1)[:, None]
    a, b = [np.linalg.solve((z / norms).T, (x / norms).T).T for x in (y, n)]
    c, d = clock.off(a), clock.off(b)
    keep = np.linalg.norm(d, axis=1) > 1e-9 * np.linalg.norm(b, axis=1)
    assert np.array_equal(
        keep, np.linalg.norm(c, axis=1) > 1e-9 * np.linalg.norm(a, axis=1)
    )
    idx = np.where(keep)[0]
    if len(idx) < 5:
        raise ValueError("too few mixed rows")
    t = (c[keep] * d[keep].conj()).sum(axis=1) / (abs(d[keep]) ** 2).sum(axis=1)
    g = a[keep] - t[:, None] * b[keep]
    diag = g[np.arange(len(idx)), idx]
    assert min(abs(diag)) > 1e-10 * max(abs(diag))
    assert np.linalg.norm(g - diag[:, None] * np.eye(6)[keep]) < 1e-9 * np.linalg.norm(
        g
    )
    # A pure row is an invariant coordinate of the two filters. Dropping
    # its row AND column removes exactly one eigenvalue.
    u = a[np.ix_(idx, idx)] / diag[:, None]
    eig = np.linalg.eigvals(u)
    dist = abs(eig - eig[0])
    small = dist < dist.max() / 2
    if small.sum() > 2:
        small = ~small
    assert small.sum() in (1, 2) and (~small).sum() in (3, 4)
    y0, y1 = eig[small].mean(), eig[~small].mean()
    proj = (u - y0 * np.eye(len(idx))) / (y1 - y0)
    np.testing.assert_allclose(proj @ proj, proj, rtol=1e-8, atol=1e-8)
    assert abs(np.trace(proj) - (~small).sum()) < 1e-8
    ratio = y1 / y0
    wait = (y1 - 1) / (y0 - 1)
    assert abs(wait.imag) < 1e-10 and 0 < wait.real < 1 < abs(ratio)
    p = float((1 - wait.real**2) / (abs(ratio) ** 2 - wait.real**2))
    phase = float(-np.angle(ratio))
    scaled = t * y0 / (y0 - 1)
    gap = np.angle(scaled) / phase
    assert np.ptp(gap) < 1e-8
    # Row 1 mixes both groups at every endpoint in this experiment.
    u1 = float(abs(scaled[idx.tolist().index(1)]) ** 2 * (1 - p) / p)
    return dict(
        p=p,
        q=p * float(abs(ratio) ** 2),
        phase=phase,
        gap=float(gap.mean()),
        rows=len(idx),
        odds=u1,
    )


def invert(a, b):
    """Two different prices with one relative efficiency per row."""
    x = np.array([[1 / v["p"], 1] for v in (a, b)])
    slope, intercept = np.linalg.solve(x, [1 / v["odds"] for v in (a, b)])
    assert slope > 0 and intercept < 0
    return float(-intercept / slope), float(np.sqrt(-1 / intercept))


def gains(j):
    i = np.arange(6)
    return np.array(
        [
            0.18 + 0.07 * ((i + j) % 6),
            0.20 + 0.08 * ((2 * i + 3 * j) % 6),
            0.85 - 0.09 * ((i + 4 * j) % 6),
        ]
    )


def panel(sign):
    report = {}
    for path, extra in measure.routes():
        if extra:
            continue
        key = "".join(map(str, path))
        original, tag = clock.expose(path, sign, with_upper=True)
        reference = clock.read(*original)
        detector = gains(path[-1])
        observed = detector[:, :, None] * np.array(original)
        v = rates(*observed)
        # The second row is the two-hold analysis. Use its receiver
        # tag 4 as a separate pure doublet measurement.
        detected = detector * tag
        ratio = detected[1, 1] / detected[2, 1]
        single_odds = ratio**2 / v["odds"]
        v["upper"] = float(single_odds / (1 + single_odds))
        assert abs(v["upper"] - reference["upper"]) < 1e-8
        assert v["rows"] == (5 if path[-1] == 2 else 6)
        for k, target in (
            ("p", "p0"),
            ("q", "p1"),
            ("gap", "phase_gap"),
            ("phase", "angle"),
        ):
            assert abs(v[k] - reference[target]) < 1e-8
        # Exact observational rival at the inserted contact only. Halve
        # the upper tick probability, leave the phase fixed, and change
        # the retention probabilities of the two reports.
        upper = reference["upper"]
        change = np.array([1.0, np.sqrt(0.5), np.sqrt((1 - upper / 2) / (1 - upper))])
        alternative = detector / change[:, None]
        assert alternative.min() > 0 and alternative.max() <= 1
        rival = alternative[:, :, None] * (change[:, None, None] * np.array(original))
        np.testing.assert_allclose(rival, observed, atol=0, rtol=1e-12)
        rival_tag = alternative * (change[:, None] ** 2 * tag)
        assert abs(rival_tag[1, 1] / detected[1, 1] - np.sqrt(0.5)) < 1e-10
        report[key] = v
    k, g = invert(report["0123401"], report["0432121"])
    j, h = invert(report["012"], report["0432"])
    assert abs(k - j) < 1e-8
    for home, fitted in ((1, g), (2, h)):
        _, ready, wait = gains(home)
        assert abs(fitted - ready[1] / wait[1]) < 1e-8
    held = report["01"]
    expected = g**2 * k * held["p"] / (1 - k * held["p"])
    assert abs(expected - held["odds"]) < 1e-8
    assert abs(np.log(k) / np.log(held["q"] / held["p"]) - held["gap"]) < 1e-8
    # Only change the relative gain on the held setting.
    missed = abs(0.9**2 * held["odds"] - expected) / expected
    assert abs(missed - 0.19) < 1e-8
    return dict(
        rates={
            key: {name: round(x, 7) for name, x in v.items()}
            for key, v in report.items()
        },
        ratio=round(k, 7),
        independent=round(j, 7),
        gains=[round(g, 7), round(h, 7)],
        held=round(expected, 7),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    return {str(s): panel(s) for s in (1, -1)}


def verify():
    results = collect()
    assert same(results, json.loads(RECEIPT.read_text()))
    return results


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        RECEIPT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["1"]["ratio"])
