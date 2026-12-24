"""Coarsen two visits while retaining the outside transaction record through consent."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.special import expit, log_ndtr

from ...chime import sphere
from ...unison_loom import balance, reader
from .. import clock_trial
from ..causal_clock.records import words
from ..conditional_entropy import archive
from ..seal_survey import larger, records
from ..wall_clock import replication

HERE = Path(__file__).parent
THRESHOLD = np.log(200 * 24 / 0.01)


def matching(mesh, partners, opens):
    """The induced matching of unison_loom.later.candidates, reused in each block."""
    a, b = mesh.pair.T
    order = np.argsort(mesh.slot.sum(axis=1), kind="stable")
    block = np.column_stack((mesh.pair, partners[a], partners[b])).tolist()
    pair = mesh.pair.tolist()
    taken = []
    for t in range(1, len(opens), 2):
        pref = (opens[t, a] + opens[t, b]) % 2
        ids = order[np.argsort(-pref[order], kind="stable")]
        busy = [False] * mesh.n
        for e in ids.tolist():
            i, j = pair[e]
            if not (busy[i] or busy[j]):
                taken.append((t, e))
                for x in block[e]:
                    busy[x] = True
    return np.array(taken, dtype=int).reshape(-1, 2).T


def collect(info, tape):
    mesh = reader.layout(info)
    peers = np.array(info["partners"])
    book = words(info, mesh)
    T = len(book)
    a, b, r, s = book.transpose(2, 0, 1)
    np.testing.assert_array_equal(a + b, r + s)
    np.testing.assert_array_equal(
        r, (a + b) // 2 + ((a + b) % 2) * (tape["lo"] > tape["hi"])
    )
    log = sphere._codes(info).reshape(mesh.n, T, 3).transpose(1, 0, 2).astype(int)
    opens = log[:, :, 0] // 27
    t, e = matching(mesh, peers, opens)
    odd = (a[t, e] + b[t, e]) % 2 == 1
    t, e = t[odd], e[odd]
    q = a[t, e] + b[t, e] - 2
    x = r[t, e] != 1
    incoming = a[t, e] != 1
    np.testing.assert_array_equal(x, q * (tape["lo"][t, e] - tape["hi"][t, e]) > 0)
    homes = mesh.pair[e]
    offsets = mesh.slot[e, :][:, :, None] + [1, 2]
    slot = offsets % 3
    who = homes[:, :, None]
    others = peers[who, slot]
    earlier = opens[t[:, None, None], others]
    prior = (earlier == 1 + q[:, None, None]).sum(2)
    before = prior[:, 0] - prior[:, 1]
    # Use every eligible first encounter for the prospective test.
    pre = dict(t=t, e=e, q=q, bit=x, g=before, start=incoming)
    reached = t + 1 < T
    at = np.minimum(t[:, None, None] + offsets // 3, T - 1)
    events = log[at, who, slot]
    own = events // 27
    other = (events // 9) % 3
    stays = (own == (events // 3) % 3) & (other == events % 3)
    ok = reached & (stays & ((other == 1) | (other == 1 + q[:, None, None]))).all(
        axis=(1, 2)
    )
    same = (other == 1 + q[:, None, None]).sum(2)
    g = same[:, 0] - same[:, 1]
    v = np.where(x, 2 - g, 2 + g)
    count = (other != own).sum((1, 2))
    np.testing.assert_array_equal(v[ok], count[ok])
    t, e = t[ok], e[ok]
    np.testing.assert_array_equal(book[t + 1, e, :2], book[t, e, 2:])
    final = book[t + 1, e, 2] != 1
    z = q[ok] * (tape["lo"][t, e] - tape["close"][t - 1, e]) / np.sqrt(18)
    return (
        mesh,
        r - a,
        pre,
        dict(
            t=t,
            e=e,
            q=q[ok],
            bit=x[ok],
            g=g[ok],
            prior=before[ok],
            u=same[ok],
            start=incoming[ok],
            end=final,
            z=z,
        ),
    )


def predict(rows, mask=None, *, side=False):
    if mask is None:
        mask = slice(None)
    y, g = rows["bit"][mask], rows["g"][mask]
    u = g * np.log(4)
    p = expit(u)

    def ll(z):
        return float(-np.logaddexp(0, np.where(y, -z, z)).sum())

    result = dict(
        n=len(p),
        plus=int(y.sum()),
        expected=float(p.sum()),
        unequal=int((g != 0).sum()),
        toward=int(((g * (2 * y - 1)) > 0).sum()),
        gain=ll(u) - ll(0),
        reverse=ll(-u) - ll(0),
    )
    if side:
        z = rows["z"][mask]
        v = log_ndtr(z) - log_ndtr(-z)
        result.update(one_side=ll(u + v) - ll(u), wrong_side=ll(u - v) - ll(u))
    return result


def motion(pre, rows):
    back = rows["start"] == rows["end"]
    return dict(
        before=predict(pre),
        after=predict(rows, side=True),
        unchanged=predict(rows, rows["g"] == rows["prior"], side=True),
        back=predict(rows, back, side=True),
        excursion=int(np.count_nonzero(back & (rows["start"] != rows["bit"]))),
        counts=[
            [int(((rows["g"] == g) & (rows["bit"] == b)).sum()) for b in (0, 1)]
            for g in range(-2, 3)
        ],
    )


def electric(info, tape, gain, rows):
    """Estimate the response to the compensated transfer on an independent instrument."""
    C = balance.loops(info, balance.design(info)[0])
    B = C * (2 / abs(C).sum(0))
    z = (2 * tape["rate"][:, :, 1] - 3 * tape["rate"][:, :, 3]) / 5
    F = tape["close"] - (tape["lo"] + tape["hi"]) / 2 + z @ B.T
    out = {}
    back = rows["start"] == rows["end"]
    for field, mask in [
        ("all", np.ones(len(back), bool)),
        ("back", back),
        ("source", rows["g"] != 0),
        ("source_back", back & (rows["g"] != 0)),
    ]:
        t, e, q, y, g, start, end = (
            rows[k][mask] for k in ("t", "e", "q", "bit", "g", "start", "end")
        )
        np.testing.assert_array_equal(gain[t, e], q * (y.astype(int) - start))
        np.testing.assert_array_equal(gain[t + 1, e], q * (end.astype(int) - y))
        p = expit(g * np.log(4))
        u = y - p
        W = np.zeros_like(F)
        W[t, e] = q * u / 2
        W[t + 1, e] = -q * u / 2
        variance = 6 * (W * W).sum() + 39 / 25 * ((W @ B) ** 2).sum()
        observed = (W * F).sum() + u @ ((start.astype(float) + end) / 2 - p)
        expected = u @ u
        W[t + 1, e] *= -1
        blank = (W * F).sum() - u @ ((end.astype(float) - start) / 2)
        out[field] = dict(
            observed=float(observed),
            expected=float(expected),
            variance=float(variance),
            blank=float(blank),
        )
    return out


def cuts(rows):
    out = []
    for t in np.unique(rows["t"]):
        ids = np.flatnonzero(rows["t"] == t)
        if (rows["g"][ids] != 0).any():
            out.append(
                dict(
                    write=int(t) + 1,
                    n=len(ids),
                    sources=int((rows["g"][ids] != 0).sum()),
                )
            )
    return out


def jobs(data, extra, large):
    yield from archive.jobs(data, extra)
    for k, row in json.loads(
        (records.generate.HERE / "spindle.json").read_bytes()
    ).items():
        yield "sample", k, records.SAMPLE / "spindle", row
    for key in larger.KEYS:
        yield "L3", key, large, None


def extract(job):
    panel, key, base, row = job
    pin = None
    if panel == "L3":
        info, tape, _, _ = larger.read(base, "spindle", key)
    elif base is None:
        name, pin, info, tape, _, _ = replication.deliveries(row)
        if name != key:
            raise ValueError("wrong booking")
    else:
        info, tape, _ = clock_trial.read(base, key, row)
    return pin, info, tape


def one(job):
    pin, info, tape = extract(job)
    _, gain, pre, rows = collect(info, tape)
    choices = cuts(rows)
    return (
        job[1],
        pin,
        dict(
            panel=job[0],
            motion=motion(pre, rows),
            electric=electric(info, tape, gain, rows),
            best=max(choices, key=lambda c: c["n"], default=None),
        ),
    )


def total(entries):
    if not isinstance(entries[0], dict):
        if isinstance(entries[0], list):
            return np.array(entries).sum(0).tolist()
        return sum(entries)
    return {k: total([r[k] for r in entries]) for k in entries[0]}


def run(data, extra, large):
    cases, pins = {}, {}
    with ProcessPoolExecutor(max_workers=3) as pool:
        for key, pin, r in pool.map(one, jobs(data, extra, large)):
            if key in cases:
                raise ValueError("duplicate booking")
            cases[key] = r
            if pin is not None:
                pins[key] = pin, None
            print(key, r["best"], flush=True)
    replication.combine(pins, lambda z: len(z))
    if len(cases) != 180:
        raise ValueError("missing settlement")
    panels = {}
    for level in ("L2", "L3"):
        selected = [r for k, r in cases.items() if k.startswith(level)]
        panels[level] = {
            k: total([s[k] for s in selected]) for k in ("motion", "electric")
        }
    return dict(threshold=THRESHOLD, panels=panels, cases=cases)


def parser():
    p = argparse.ArgumentParser()
    for key in ("data", "extra", "large"):
        p.add_argument(key, type=Path)
    return p


if __name__ == "__main__":
    result = run(**vars(parser().parse_args()))
    (HERE / "read.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
