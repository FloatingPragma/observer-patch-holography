"""Compare two delivered-record link calculations at the 255 marked B signs."""

import json
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection as field
from ...unison_loom import reader
from ...unison_spindle import law as spindle
from ...unison_weave.law import PLUS, TEST, setup
from ..compass import late
from . import packet, relay

HERE = packet.HERE
RATES = (1.0, 0.0, 0.8)
PAD = 1e-7


def native_sign(row, links, angles, lab, address, axes):
    m, b = row["stations"][1:]
    t = row["answer"] - 1
    im, ib = row["slots"]
    turns = np.stack(
        [
            (spindle.BASIS * np.exp(-1j * spindle.THETA * v * spindle.FREQUENCIES))
            @ spindle.BASIS.conj().T
            for v in RATES
        ]
    )
    vec = np.tile(PLUS[:, None], (3, 1, 1))

    def pulse(a, h, j):
        e = address[h, j]
        c = np.expm1(1j * angles[a, e])
        p = np.eye(5) + c * ports.P[axes[e]] + c.conj() * ports.Q[axes[e]]
        return p if h < j else p.conj().T

    for k, visits in ((t - 1, lab[t - 1, m]), (t, lab[t, m, : im + 1])):
        vec = turns @ vec
        for j in visits:
            vec = pulse(k, m, j) @ vec
    u = links[address[m, b]]
    vec = (u if m < b else u.conj().T) @ vec
    for j in lab[t, b, ib + 1 :]:
        vec = pulse(t, b, j) @ vec
    return abs(np.sum(TEST[b % 2].conj() * vec[:, :, 0], axis=1)) ** 2


def taylor_sign(row, links, delta, lab, addresses, axes):
    m, b = row["stations"][1:]
    t = row["answer"] - 1
    pts = [(m, int(u)) for u in lab[t - 1, m]]
    for u in lab[t, m]:
        pts.append((m, int(u)))
        if u == b:
            break
    pts.extend((b, int(j)) for j in lab[t, b, list(lab[t, b]).index(m) + 1 :])
    ids = [addresses[tuple(sorted(pair))] for pair in pts]
    x = np.array(
        [
            (1 if i < j else -1) * delta[t - int(k < 3), ids[k]] / np.sqrt(12)
            for k, (i, j) in enumerate(pts)
        ]
    )
    n = len(row["angles"])
    np.testing.assert_allclose(row["angles"], x[:n], atol=1e-12, rtol=0)
    np.testing.assert_array_equal(row["edges"], ids[:n])
    np.testing.assert_array_equal(row["ports"], axes[ids[:n]])
    vec = np.stack([relay.incoming(row, r) for r in RATES]).T
    u = links[ids[n - 1]]
    vec = (u if m < b else reader.adjoint(u)) @ vec
    for gate in reader.pulses(ports.H[axes[ids[n:]]], x[n:]):
        vec = gate @ vec
    return abs(vec[0] + (-1j if b % 2 else 1) * vec[3]) ** 2 / 2


def forecasts(info, delta, words, lab, address, rows):
    mesh = field.Mesh(info)
    axes = setup(info)[-1]
    angle = np.sqrt(field.S) * delta / 2
    c = np.expm1(1j * angle[0, :, None, None])
    u = np.eye(5) + c * ports.P[axes] + c.conj() * ports.Q[axes]
    e = np.zeros_like(u)
    alt = reader.layout(info)
    lookup = {tuple(pair): i for i, pair in enumerate(alt.pair)}
    v = reader.pulses(ports.H[alt.port], delta[0] / np.sqrt(12))
    f = np.zeros_like(v)
    np.testing.assert_array_equal(mesh.ends, alt.pair)
    lo, hi = mesh.ends.T
    by_time = defaultdict(list)
    for row in rows:
        by_time[row["answer"]].append(row)
    last = max(by_time)
    out = []
    for t in range(last):
        for row in by_time[t + 1]:
            p = native_sign(row, u, angle, lab, address, axes)
            q = taylor_sign(row, v, delta, lab, lookup, alt.port)
            if not (
                np.isfinite([p, q]).all()
                and np.min([p, q]) >= 0
                and np.max([p, q]) <= 1
            ):
                raise ArithmeticError("invalid probability")
            m, b = row["stations"][1:]
            edge = address[m, b]
            out.append(
                dict(
                    answer=t + 1,
                    stations=row["stations"],
                    group=row["group"],
                    post_slots=int(2 - row["slots"][1]),
                    native=p.tolist(),
                    taylor=q.tolist(),
                    error=float(np.max(abs(p - q))),
                    link_error=float(np.max(abs(u[edge] - v[edge]))),
                )
            )
        if t + 1 == last:
            break
        # Read the lower home in the native branch and the upper in the other.
        a = words[t, lo, (lab[t, lo] == hi[:, None]).argmax(1)].astype(int)
        gain = a // 3 % 3 - a // 27
        u, e = mesh.step(u, e, gain)
        b = words[t, hi, (lab[t, hi] == lo[:, None]).argmax(1)].astype(int)
        current = b // 27 - b // 3 % 3
        np.testing.assert_array_equal(gain, current)
        _, grad = reader.loops_and_gradient(alt, v)
        f += current[:, None, None] * reader.Y - reader.H * grad
        v = v @ reader.drift(f)
    return out


def history(job):
    root, key = job
    words, lab, _, address = packet.read(key)
    meta = json.loads((HERE / "relay.json").read_bytes())["starts"][key]
    rows = [r for r in meta["emissions"] if r["reason"] == "read"]
    for idx, (info, tape) in enumerate(late.deliveries(key, root)):
        np.testing.assert_array_equal(lab, tape["lab"])
        np.testing.assert_array_equal(
            words.transpose(1, 0, 2).reshape(1280, -1), sphere._codes(info)
        )
        values = tape["lo"] - tape["hi"]
        if idx == 0:
            delta = values
        else:
            np.testing.assert_array_equal(values, delta)
        del tape
    if idx != 1:
        raise ValueError("incomplete receivers")
    print(key, "verified deliveries", file=sys.stderr, flush=True)
    clean = [{k: v for k, v in r.items() if k != "signs"} for r in rows]
    out = forecasts(info, delta, words, lab, address, clean)
    signs = {(r["answer"], r["stations"][2]): r["signs"][1] for r in rows}
    if len(signs) != len(rows):
        raise ValueError("duplicate release")
    for item in out:
        item["sign"] = signs.pop((item["answer"], item["stations"][2]))
    if signs:
        raise ValueError("missing release")
    report = summarize(out, info["passes"])
    print(key, report["prefix"], file=sys.stderr, flush=True)
    return key, report


def summarize(out, end):
    failed = next((r["answer"] for r in out if r["error"] > PAD), None)
    ok = [r for r in out if failed is None or r["answer"] < failed]
    p = np.array([r["native"] for r in ok])
    seen = np.array([r["sign"] == 1 for r in ok])
    observed = np.where(seen[:, None], p, 1 - p)
    if np.min(observed[:, 0]) <= PAD:
        raise ArithmeticError("unresolved small sign probability")
    pmf = np.ones(1)
    for prob in p[:, 0]:
        pmf = np.convolve(pmf, [1 - prob, prob])
    k = int(seen.sum())
    tail = float(min(1.0, 2 * pmf[: k + 1].sum(), 2 * pmf[k:].sum()))
    score = np.sum(
        np.log(observed[:, 0, None] - PAD) - np.log(observed[:, 1:] + PAD), axis=0
    )
    matched = [
        dict(**r, verified=(failed is None or r["answer"] < failed))
        for r in out
        if tuple(r["stations"]) == relay.STATIONS and r["group"] in ("low", "high")
    ]
    return dict(
        total=len(out),
        post_slots=sum(r["post_slots"] > 0 for r in out),
        first_failure=failed,
        prefix=dict(
            through=end if failed is None else failed - 1,
            n=len(ok),
            positive=k,
            nominal_count_tail=tail,
            nominal_sd=float(np.sqrt(np.sum(p[:, 0] * (1 - p[:, 0])))),
            with_post_pulses=sum(r["post_slots"] > 0 for r in ok),
            last_scored_answer=ok[-1]["answer"],
            predicted=p.sum(0).tolist(),
            max_error=max(r["error"] for r in ok),
            log_vs_stop_slow=score.tolist(),
        ),
        matched=matched,
        forecasts=out,
    )


def report(root):
    meta = relay.report()
    if packet.archive.digest(root / "manifest.json") != packet.pins()["manifest"]:
        raise ValueError("different settlement")
    with ProcessPoolExecutor(max_workers=2) as pool:
        starts = dict(pool.map(history, [(root, key) for key in packet.keys()]))
    return dict(
        manifest=packet.pins()["manifest"],
        relay=meta["source"],
        rates=RATES,
        tolerance=PAD,
        starts=starts,
    )


def compact():
    """Recheck the stored streams, eligibility, numerical cut and sign arithmetic."""
    saved = json.loads((HERE / "calibration.json").read_bytes())
    meta = relay.report()
    if (
        saved["manifest"] != packet.pins()["manifest"]
        or saved["relay"] != meta["source"]
        or saved["rates"] != list(RATES)
        or saved["tolerance"] != PAD
        or list(saved["starts"]) != packet.keys()
    ):
        raise ValueError("different calibration")
    data = json.loads((HERE / "relay.json").read_bytes())["starts"]
    for key, run in saved["starts"].items():
        forecasts = run["forecasts"]
        verified = sorted(
            (r for r in data[key]["emissions"] if r["reason"] == "read"),
            key=lambda r: r["answer"],
        )
        for row, item in zip(verified, forecasts, strict=True):
            if (
                any(row[k] != item[k] for k in ("stations", "group", "answer"))
                or item["sign"] != row["signs"][1]
                or item["post_slots"] != 2 - row["slots"][1]
            ):
                raise ValueError("different event")
            p = np.array([item["native"], item["taylor"]])
            if (
                p.shape != (2, 3)
                or not np.all((p >= 0) & (p <= 1))
                or item["error"] != np.max(abs(p[0] - p[1]))
            ):
                raise ValueError("inconsistent probability pair")
        saved["starts"][key] = summarize(
            forecasts, packet.archive.cases()[key]["writes"]
        )
    return saved


if __name__ == "__main__":
    result = report(Path(sys.argv[1])) if len(sys.argv) > 1 else compact()
    print(json.dumps(result, indent=1, allow_nan=False))
