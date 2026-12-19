"""Stationary hand on the same prefix as the first-movement assay."""

import json
from collections import Counter
from math import cos, sqrt
import numpy as np
from scipy.stats import binomtest
from ...chime import ports
from ...unison_spindle import law as spindle
from ...unison_weave.law import PLUS
from ..local_signal import packet
from . import read, run as r, paired_run as book

EPS = 1e-11
THETA = spindle.THETA


def windows(view=book.VIEW):
    meta = json.loads((view / "manifest.json").read_bytes())
    path = view / "records.npz"
    if (
        r.s.digest(path) != meta["records"]
        or list(meta["cases"]) != list(book.BOOK)
        or any(meta[k] != v for k, v in book.pin().items() if k != "numpy")
    ):
        raise ValueError("wrong panel")
    with np.load(path) as z:
        array = dict(z)
    for i, (key, setting) in enumerate(book.BOOK.items()):
        info = meta["cases"][key]
        seals = info["seals"]
        if (
            tuple(info["setting"]) != setting
            or tuple(x["receiver"] for x in seals) != book.control.HOMES
            or len({x["active_sha256"] for x in seals}) != 1
            or any(x["last_repair"] != info["writes"] for x in seals)
            or info["strict"] != 1 + abs(setting[2])
            or info["writes"] < 3
            or (setting[-1] is None and info["writes"] != 3)
        ):
            raise ValueError("different settlement")
        yield setting, info, {k: a[i] for k, a in array.items()}


def verify(setting, p):
    _, q, s, _, bits = setting
    _, mesh, idx, ids, direction = r.chart()
    lab = p["lab"]
    words = p["word"]
    now, peer, after, other = [words.astype(int) // k % 3 for k in (27, 9, 3, 1)]
    values = np.ones(80, int)
    values[[0, 4, 12, 13]] += [-s, s, q, -q]
    np.testing.assert_array_equal(now[0, :, 0], values)
    np.testing.assert_array_equal(p["initial"], values)
    np.testing.assert_array_equal(now + peer, after + other)
    np.testing.assert_array_equal(now[:, :, 1:], after[:, :, :-1])
    np.testing.assert_array_equal(now[1:, :, 0], after[:-1, :, -1])
    np.testing.assert_array_equal(np.abs(p["hand"]), r.s.law.trigger(words))
    a, b = mesh.pair.T

    def contact(i, j):
        return packet.contact(lab[:, i], words[:, i], j)[1].astype(int)

    x = contact(a, b)
    y = contact(b, a)
    i, j, k, later = [x // m % 3 for m in (27, 9, 3, 1)]
    np.testing.assert_array_equal(27 * j + 9 * i + 3 * later + k, y)
    np.testing.assert_array_equal(k, (i + j + (p["lo"] > p["hi"])) // 2)
    gain = np.zeros((3, 120), int)
    gain[0, idx[0, 4]] = s
    c = direction * p["close"][1, ids]
    rank = read.priority(c, q)
    np.testing.assert_array_equal(lab[2, 12], np.array(r.TOWARD)[rank])
    if bits is None:
        gain[2, idx[13, 15]] = q
        gain[2, idx[12, 15]] = -q
        np.testing.assert_array_equal(k - i, gain)
        if (
            np.any((now[:, 12] != after[:, 12]) & ((now[:, 12] + peer[:, 12]) % 2 == 1))
            or not p["hand"][2, 12]
            or not np.all(after[2, :, -1] == 1)
        ):
            raise ValueError("hand was transported or missed")
        return None
    np.testing.assert_array_equal((k - i)[:2], gain[:2])
    diffs = np.flatnonzero(now[2, 12] != after[2, 12])
    slot = int(diffs[0]) if len(diffs) else 3
    if np.any(peer[2, 12, : slot + 1] != 1):
        raise ValueError("unplanned encounter")
    ok = (p["lo"][2, ids] > p["hi"][2, ids]) == (q * direction < 0)
    observed = int(rank[slot]) if slot < 3 else 3
    if read.first(rank, ok) != observed:
        raise ValueError("first movement")
    return observed


def pulse(p):
    _, _, _, ids, orient = r.chart()
    return (p["lo"][:, ids] - p["hi"][:, ids]) * orient / np.sqrt(12)


def amplitudes(angles, orders):
    """Input at 12 only. Return coefficients of the final free turn."""
    _, mesh, _, ids, _ = r.chart()
    port = mesh.port[ids]
    order = {peer: i for i, peer in enumerate(r.TOWARD)}
    u = PLUS.copy()
    for t, row in enumerate(orders):
        if t == 2:
            u = spindle.BASIS * (spindle.BASIS.conj().T @ u)
        else:
            u = spindle.STEP @ u
        for peer in row:
            j = order[peer]
            g = port[j]
            c = np.expm1(1j * angles[t, j])
            u = (np.eye(5) + c * ports.P[g] + c.conjugate() * ports.Q[g]) @ u
    return PLUS.conj() @ u


def probability(coeff, turn):
    phase = np.exp(-1j * turn * THETA * spindle.FREQUENCIES)
    return np.abs(coeff @ phase) ** 2


def likelihood(coef, y, b):
    p = probability(coef, b)
    return np.where(y == 1, p, 1 - p)


def confidence(coef, y):
    native = float(np.log(likelihood(coef, y, 1.0)).sum())
    cuts = []

    # Width 2^(-16), with interval screening. No regularity of the likelihood
    # surface other than a derivative bound on each probability is needed.
    def visit(a, b):
        m = (a + b) / 2
        like = likelihood(coef, y, m)
        pad = 1.5 * (b - a) + 1.0e-12
        upper = np.log(np.minimum(1, like + pad)).sum()
        if native - upper > np.log(1000) + 1.0e-9:
            return
        certified = (
            like.min() > pad
            and native - np.log(like - pad).sum() < np.log(1000) - 1.0e-9
        )
        if certified or b - a <= 2.0**-16:
            if cuts and cuts[-1][1] == a:
                cuts[-1][1] = b
            else:
                cuts.append([a, b])
        else:
            visit(a, m)
            visit(m, b)

    visit(0.0, 2.0)
    return dict(
        outer=cuts,
        log_e={
            str(b): float(native - np.log(likelihood(coef, y, b)).sum())
            for b in (0, 0.8, 1, 172 / 171, 2)
        },
        max_tv=sqrt(1 - cos(THETA * np.ptp(spindle.FREQUENCIES) / 342) ** (2 * len(y))),
    )


def compare(prep):
    _, _, idx, ids, orient = r.chart()
    blank = prep[0]
    i = idx[0, 4]

    def cost(p):
        return p["close"][0, i] ** 2 / 12

    gap = abs((cost(prep[1]) + cost(prep[-1])) / 2 - cost(blank) - 1 / 12)
    if gap > EPS:
        raise ValueError("source cost")
    errors = []
    for s in r.SIGNS:
        arm = prep[s]
        np.testing.assert_allclose(pulse(arm), pulse(blank), rtol=0, atol=EPS)
        np.testing.assert_array_equal(arm["lab"][:2, 12], blank["lab"][:2, 12])
        c = orient * (arm["close"][1, ids] - blank["close"][1, ids])
        change = (arm["rate"][1, 0] - blank["rate"][1, 0]).reshape(2, 2)
        calc = read.impulse(change[:, 0] + 1j * change[:, 1])
        np.testing.assert_allclose(c, calc, rtol=0, atol=EPS)
        errors.append(np.max(abs(c - calc)))
    return gap, float(max(errors))


def score(coef, rival, y):
    actual = probability(coef, 1)
    expected = float(actual.sum())
    sd = float(np.sqrt(np.sum(actual * (1 - actual))))
    positive = int((y == 1).sum())
    llr = float(np.log(likelihood(coef, y, 1) / likelihood(rival, y, 1)).sum())
    return dict(
        n=len(y),
        plus=positive,
        expected=expected,
        sd=sd,
        z=(positive - expected) / sd,
        log_e_vs_blank_order=llr,
    )


def audit():
    _, _, idx, _, _ = r.chart()
    samples = {}
    counts = Counter()
    writes = strict = 0
    for setting, info, p in windows():
        seed, q, s, _, bits = setting
        writes += info["writes"]
        strict += info["strict"]
        observed = verify(setting, p)
        if bits is not None:
            same = samples[seed, q][s]
            for k in p:
                if k in ("initial", "ballot"):
                    np.testing.assert_array_equal(p[k], same[k])
                else:
                    np.testing.assert_array_equal(p[k][:2], same[k][:2])
            np.testing.assert_allclose(
                abs(pulse(p)), abs(pulse(same)), rtol=0, atol=EPS
            )
            counts[q, s, observed] += 1
        else:
            samples.setdefault((seed, q), {})[s] = p
    movement = {}
    for q in r.SIGNS:
        for s in r.LEVELS:
            nums = [counts[q, s, i] for i in range(4)]
            if sum(nums) != 48 or sum(nums[:2]) != (30 if s else 28):
                raise ValueError("wrong pattern")
            movement[f"q{q}_s{s}"] = nums
    cases = []
    cost_error = field_error = 0.0
    cross = Counter()
    for (_, q), triplet in samples.items():
        e, c = compare(triplet)
        cost_error = max(cost_error, e)
        field_error = max(field_error, c)
        e0 = idx[0, 4]
        blank = triplet[0]
        s = int(np.sign(blank["lo"][0, e0] + blank["hi"][0, e0]))
        arm = triplet[s]
        orders = arm["lab"][:, 12]
        desired = [8, 15, 16] if q * s > 0 else [16, 15, 8]
        np.testing.assert_array_equal(orders[-1], desired)
        coeff = amplitudes(pulse(arm), orders)
        rival = amplitudes(pulse(arm), blank["lab"][:, 12])
        cases.append((s, q, coeff, rival, int(arm["hand"][2, 12])))
        cross[triplet[-1]["hand"][2, 12], triplet[1]["hand"][2, 12]] += 1
    s, q, coeff, rival, y = map(np.array, zip(*cases, strict=True))
    success = int((y == -s).sum())
    return dict(
        source=r.s.digest(book.VIEW / "manifest.json"),
        runs=len(book.BOOK),
        writes=writes,
        strict=strict,
        cost_error=cost_error,
        field_error=field_error,
        movement=movement,
        matched_signs=[[cross[u, v] for v in r.SIGNS] for u in r.SIGNS],
        hits=success,
        n=len(y),
        one_sided=binomtest(success, len(y), 0.5, alternative="greater").pvalue,
        clock=score(coeff, rival, y),
        by_source={
            str(pol): score(coeff[s == pol], rival[s == pol], y[s == pol])
            for pol in r.SIGNS
        },
        by_probe={
            str(pol): score(coeff[q == pol], rival[q == pol], y[q == pol])
            for pol in r.SIGNS
        },
        rates=confidence(coeff, y),
    )


if __name__ == "__main__":
    print(json.dumps(audit(), indent=1, allow_nan=False))
