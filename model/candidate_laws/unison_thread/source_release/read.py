"""What a source comparison, local loops, closings and first motion can test."""

from io import BytesIO
import json
from pathlib import Path
import sys
from zipfile import ZipFile
import numpy as np
from ..local_signal import packet
from . import run as r

EPS = 1.0e-11
PHASE = np.exp(1j * np.array([1 / 9, -1 / 6]))
DEST = r.TOWARD + (None,)


def verify(p, q, source):
    _, mesh, idx, ids, orient = r.chart()
    old, peer, new, other = [p["word"].astype(int) // i % 3 for i in (27, 9, 3, 1)]
    if old.shape != (3, 80, 3) or not all(np.isfinite(v).all() for v in p.values()):
        raise ValueError("invalid window")
    if np.any(p["word"] > 80) or np.any(p["lo"] == p["hi"]):
        raise ValueError("invalid reading")
    np.testing.assert_array_equal(old[0, :, 0], r.initial(q, source))
    np.testing.assert_array_equal(p["initial"], old[0, :, 0])
    np.testing.assert_array_equal(old[1:, :, 0], new[:-1, :, -1])
    np.testing.assert_array_equal(old[:, :, 1:], new[:, :, :-1])
    np.testing.assert_array_equal(old + peer, new + other)
    np.testing.assert_array_equal(np.abs(p["hand"]), r.s.law.trigger(p["word"]))
    # Check both copies of all 360 contacts and independently decode gains.
    a, b = mesh.pair.T

    def slot(home, partner):
        return packet.contact(p["lab"][:, home], p["word"][:, home], partner)[1].astype(
            int
        )

    left = slot(a, b)
    right = slot(b, a)
    x, y, z, w = [left // n % 3 for n in (27, 9, 3, 1)]
    np.testing.assert_array_equal(27 * y + 9 * x + 3 * w + z, right)
    np.testing.assert_array_equal(z, (x + y + (p["lo"] > p["hi"])) // 2)
    gains = np.zeros((2, 120), int)
    gains[0, idx[0, 4]] = source
    np.testing.assert_array_equal((z - x)[:2], gains)
    np.testing.assert_array_equal(p["lab"][0, [0, 4], 0], [4, 0])
    local = orient * p["close"][1, ids]
    rank = priority(local, q)
    np.testing.assert_array_equal(p["lab"][2, r.P], np.array(r.TOWARD)[rank])
    moved = np.flatnonzero(new[2, r.P] != old[2, r.P])
    stop = int(moved[0]) if len(moved) else 3
    if np.any(peer[2, r.P, : stop + 1] != 1):
        raise ValueError("not isolated")
    to = int(rank[stop]) if stop < 3 else 3
    ok = (p["lo"][2, ids] > p["hi"][2, ids]) == (q * orient < 0)
    if first(rank, ok) != to:
        raise ValueError("unexplained first departure")
    traces = p["rate"][1, 0].reshape(2, 2)
    return dict(
        out=local,
        rank=rank,
        to=to,
        free=ok,
        ring=traces[:, 0] + 1j * traces[:, 1],
        cost=float(p["close"][0, idx[0, 4]] ** 2 / 12),
        hand=int(p["hand"][2, r.P]),
    )


def first(rank, allowed):
    return next((int(i) for i in rank if allowed[i]), 3)


def priority(out, q):
    if len(np.unique(out)) != 3:
        raise ValueError("tied reading")
    return np.argsort(-q * out)


def impulse(delta):
    return np.array([1, -1, 0]) * (2 / 25) * (2 * delta[0].imag - 3 * delta[1].imag)


def predict(minus, zero, blank_close, q):
    change = PHASE * (zero - minus)
    closing = blank_close + impulse(change)
    return zero + change, closing, priority(closing, q)


def packets(view=r.VIEW):
    meta = json.loads((view / "manifest.json").read_bytes())
    if list(meta["cases"]) != list(r.BOOK) or any(
        meta[k] != v for k, v in r.pin().items() if k != "numpy"
    ):
        raise ValueError("different experiment")
    with ZipFile(view / "recordings.zip") as z:
        if z.namelist() != [k + ".npz" for k in r.BOOK]:
            raise ValueError("changed trial list")
        for key, setting in r.BOOK.items():
            info = meta["cases"][key]
            seals = info["seals"]
            raw = z.read(key + ".npz")
            if (
                r.s.sha256(raw).hexdigest() != info["file"]
                or len(info["full"]) != 64
                or tuple(info["setting"]) != setting
                or tuple(a["receiver"] for a in seals) != r.MEASURES
                or len({a["active_sha256"] for a in seals}) != 1
                or any(a["last_repair"] != info["writes"] for a in seals)
                or info["writes"] < 3
                or info["strict"] != 1 + abs(setting[4])
            ):
                raise ValueError("unverified delivery")
            with np.load(BytesIO(raw)) as f:
                p = dict(f)
            yield setting, info, p


def same_inputs(triple):
    _, _, idx, ids, _ = r.chart()
    blank = triple[0]
    for source in r.SIGNS:
        x = triple[source]
        for col in ("lo", "hi"):
            # The source's first gain shifts both source openings on 2.
            shift = np.zeros(120)
            shift[idx[0, 4]] = source
            np.testing.assert_array_equal(x[col][0], blank[col][0])
            np.testing.assert_allclose(
                x[col][1] - blank[col][1], shift, atol=EPS, rtol=0
            )
        np.testing.assert_array_equal(x["ballot"], blank["ballot"])
        np.testing.assert_array_equal(x["rate"][0], blank["rate"][0])
        np.testing.assert_allclose(
            x["close"][0] - blank["close"][0], shift, atol=EPS, rtol=0
        )
        np.testing.assert_array_equal(x["close"][0, ids], blank["close"][0, ids])
        np.testing.assert_array_equal(
            x["lo"][2] > x["hi"][2], blank["lo"][2] > blank["hi"][2]
        )


def assay(view=r.VIEW):
    samples = {}
    groups = {}
    writes = strict = 0
    for setting, info, p in packets(view):
        seed, label, perm, q, source, bits = setting
        if label != "release" and np.max(
            np.abs(p["lo"][0] - p["hi"][0])
        ) >= 1e-6 * np.sqrt(12):
            raise ValueError("initial pulse outside band")
        writes += info["writes"]
        strict += info["strict"]
        groups.setdefault((seed, label, perm, q, bits), {})[source] = p
        samples[setting] = verify(p, q, source)
    forecast = {}
    names = ("fine", "wide", "ambient", "release")
    for label in names:
        peak = np.zeros(2)
        control = np.zeros(2)
        minimum = np.full(2, np.inf)
        changes = wrong = n = 0
        gap = cost_error = measured_error = 0.0
        for (seed, arm, i, q, bits), triple in groups.items():
            if label != arm:
                continue
            same_inputs(triple)
            minus, blank, plus = [samples[seed, label, i, q, s, bits] for s in r.LEVELS]
            cost_error = max(
                cost_error,
                abs((plus["cost"] + minus["cost"]) / 2 - blank["cost"] - 1 / 12),
            )
            for v in (minus, plus):
                actual = v["out"] - blank["out"]
                calc = impulse(v["ring"] - blank["ring"])
                measured_error = max(
                    measured_error, float(np.max(np.abs(actual - calc)))
                )
            expected, c, rank = predict(minus["ring"], blank["ring"], blank["out"], q)
            peak = np.maximum(peak, abs(expected - plus["ring"]))
            gap = max(gap, float(np.max(abs(c - plus["out"]))))
            control = np.maximum(
                control, abs(plus["ring"] + minus["ring"] - 2 * blank["ring"])
            )
            minimum = np.minimum(minimum, abs(blank["ring"] - minus["ring"]))
            np.testing.assert_array_equal(rank, plus["rank"])
            if first(rank, plus["free"]) != plus["to"]:
                raise ValueError("failed held motion")
            changes += int(np.any(blank["rank"] != plus["rank"]))
            wrong += int(first(blank["rank"], plus["free"]) != plus["to"])
            n += 1
        if max(*peak, gap, cost_error, measured_error) > EPS:
            raise ValueError("field comparison outside tolerance")
        forecast[label] = dict(
            triples=n,
            peak=peak.tolist(),
            zero_phase_error=control.tolist(),
            min_contrast=minimum.tolist(),
            out_error=gap,
            cost_error=cost_error,
            measured_error=measured_error,
            unchanged_order_misses=changes,
            unchanged_movement_misses=wrong,
        )
    counts = {}
    for label in names:
        counts[label] = {}
        for q in r.SIGNS:
            for source in r.LEVELS:
                rows = [
                    a
                    for (_, g, _, sign, s, _), a in samples.items()
                    if (g, sign, s) == (label, q, source)
                ]
                actual = np.bincount([a["to"] for a in rows], minlength=4)
                expected = np.zeros(4, int)
                for a in rows:
                    expected[np.r_[a["rank"], 3]] += [4, 2, 1, 1]
                if label != "release":
                    np.testing.assert_array_equal(actual * 8, expected)
                if label in r.PANEL and sum(actual[:2]) != (
                    30 if source and label == "fine" else 28
                ):
                    raise ValueError("failed crossed response")
                counts[label][f"q{q}_s{source}"] = dict(
                    toward=int(sum(actual[:2])),
                    actual=actual.tolist(),
                    expected=(expected / 8).tolist(),
                    sharp=sum(bool(a["hand"]) for a in rows),
                )
    return dict(
        manifest=r.s.digest(view / "manifest.json"),
        runs=len(samples),
        writes=writes,
        strict=strict,
        forecast=forecast,
        counts=counts,
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        packet.pack(Path(sys.argv[1]), r.VIEW, r.BOOK)
    print(json.dumps(assay(), indent=1, allow_nan=False))
