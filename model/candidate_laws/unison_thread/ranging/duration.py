"""Variable dwell times through an actual relay. Reconstruct before attaching signs."""

from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import expm
from ...chime import ports, sphere
from ...unison_loom import connection as field, reader
from ...unison_spindle import law as spindle
from ...unison_weave.law import PLUS, TEST, setup
from .. import law, run
from . import packet, read

HERE = packet.HERE
END = 75
MATCH = [1078, 1079, 1076]
RATES = (1.0, 0.0, 0.8)
PAD = 1e-7


def forward(key):
    words, peers, wins, edges = packet.read(key)
    table = read.Contacts(words, peers, wins, edges)
    labels = json.loads((packet.archive.HERE / "late.json").read_bytes())["starts"][key]
    bins = {t: g for g in ("low", "high") for t in labels[g]["labels"]}
    rows = []
    for row in table.rows():
        if "r" not in row:
            continue
        a, m, b, q, t, d, r = map(row.get, ("a", "m", "b", "q", "t", "d", "r"))
        if not law.trigger(words[r - 1, m]):
            continue
        how, stop = table.until(b, q, table.find(b, m, r) + 1, table.last * 3)
        s = stop // 3 + 1
        if how != "move" or s <= r or table.peers[b, stop] != m:
            continue
        i = table.find(m, b, s)
        quiet = table.c[m, 3 * r : i]
        post = table.c[b, stop + 1 : 3 * s]
        if (
            np.any(quiet // 27 != quiet // 3 % 3)
            or np.any(post // 27 != post // 3 % 3)
            or not law.trigger(words[s - 1, b])
        ):
            continue
        rows.append(
            dict(
                stations=[a, m, b],
                q=q,
                t=t,
                d=d,
                reset=r,
                answer=s,
                group=bins.get(t, "middle"),
                slots=[i % 3, stop % 3],
            )
        )
    return sorted(rows, key=lambda x: (x["answer"], x["stations"])), words, peers, edges


def identity(r):
    return (*r["stations"], r["q"], r["t"], r["d"], r["reset"], r["answer"])


@lru_cache
def step(rate, native):
    if native:
        return (
            spindle.BASIS * np.exp(-1j * spindle.THETA * rate * spindle.FREQUENCIES)
        ) @ spindle.BASIS.conj().T
    return expm(-1j * spindle.THETA * rate * spindle.G)


def response(row, u, delta, peers, address, axis, native):
    _, m, b = row["stations"]
    s, r = row["answer"], row["reset"]
    rates = RATES
    if row["stations"] == MATCH and s in (25, 58):
        rates += ((3 - (s - r)) / (s - r),)
    turns = np.array([step(value, native) for value in rates])

    def pulse(t, i, j):
        e = address[i, j]
        x = (1 if i < j else -1) * delta[t, e]
        if native:
            c = np.expm1(1j * np.sqrt(field.S) * x / 2)
            return np.eye(5) + c * ports.P[axis[e]] + c.conj() * ports.Q[axis[e]]
        return reader.pulses(ports.H[axis[e]][None], np.array([x / np.sqrt(12)]))[0]

    link = u[address[m, b]]
    if m > b:
        link = link.conj().T
    if native:
        v = np.tile(PLUS[:, None], (len(turns), 1, 1))
        for label in range(r + 1, s + 1):
            v = turns @ v
            for j in peers[label - 1, m]:
                v = pulse(label - 1, m, j) @ v
                if label == s and j == b:
                    v = link @ v
                    break
        for j in peers[s - 1, b, row["slots"][1] + 1 :]:
            v = pulse(s - 1, b, j) @ v
        return v[:, [0, 3], 0] * TEST[b % 2, [0, 3]].conj()
    # Pull the two analyser rows back through B, the link and the M contacts.
    test = np.eye(5, dtype=complex)[[0, 3]] / np.sqrt(2)
    if b % 2:
        test[1] *= -1j
    for j in peers[s - 1, b, : row["slots"][1] : -1]:
        test = test @ pulse(s - 1, b, j)
    z = np.tile(test @ link, (len(turns), 1, 1))
    for k in range(s - 1, r - 1, -1):
        visits = peers[k, m]
        if k == s - 1:
            visits = visits[: list(visits).index(b) + 1]
        for j in visits[::-1]:
            z = z @ pulse(k, m, j)
        z = z @ turns
    return z @ reader.RESET


def forecast(head, delta, words, lab, address, rows):
    mesh = field.Mesh(head)
    alt = reader.layout(head)
    axes = setup(head)[-1]
    np.testing.assert_array_equal(mesh.ends, alt.pair)
    np.testing.assert_array_equal(axes, alt.port)
    c = np.expm1(1j * np.sqrt(field.S) * delta[0, :, None, None] / 2)
    u = np.eye(5) + c * ports.P[axes] + c.conj() * ports.Q[axes]
    v = reader.pulses(ports.H[alt.port], delta[0] / np.sqrt(12))
    e, f = np.zeros_like(u), np.zeros_like(v)
    lo, hi = mesh.ends.T
    out = []
    for t in range(END):
        for row in rows:
            if row["answer"] != t + 1:
                continue
            a = response(row, u, delta, lab, address, axes, True)
            b = response(row, v, delta, lab, address, alt.port, False)
            p, q = abs(a.sum(1)) ** 2, abs(b.sum(1)) ** 2
            # Uniform over the full phase circle by the triangle inequality.
            err = 2 * abs(a - b).sum(1).max()
            out.append(
                dict(
                    **row,
                    real=a.real.tolist(),
                    imag=a.imag.tolist(),
                    nominal=p.tolist(),
                    other=q.tolist(),
                    error=float(abs(p - q).max()),
                    uniform=float(err),
                )
            )
        x = words[t, lo, (lab[t, lo] == hi[:, None]).argmax(1)].astype(int)
        y = words[t, hi, (lab[t, hi] == lo[:, None]).argmax(1)].astype(int)
        gain = x // 3 % 3 - x // 27
        reverse = y // 27 - y // 3 % 3
        np.testing.assert_array_equal(gain, reverse)
        u, e = mesh.step(u, e, gain)
        _, grad = reader.loops_and_gradient(alt, v)
        f += reverse[:, None, None] * reader.Y - reader.H * grad
        v = v @ reader.drift(f)
    if len(out) != len(rows):
        raise ValueError("incomplete")
    return out


def export_one(job):
    root, key = job
    all_rows, words, peers, address = forward(key)
    rows = [r for r in all_rows if r["answer"] <= END]
    case = packet.archive.cases()[key]
    dest = root / key
    if case["files"] != {f: packet.archive.digest(dest / f) for f in run.booking.FILES}:
        raise ValueError("wrong booking")
    log = json.loads((dest / "home.json").read_bytes())
    with np.load(dest / "pass.npz") as a, np.load(dest / "versions.npz") as b:
        tape, book = dict(a), dict(b)
    law.audit(log, tape, book)
    previous = None
    seals = []
    receivers = [0, 1279] + (MATCH if key == "L3-1573002" else [])
    for home in receivers:
        info, raw, signs, seal = law.deliver(log, tape, book, home)
        if (
            "seed" in info
            or seal["receiver"] != home
            or seal["active_sha256"] != case["seals"][0]["active_sha256"]
            or (home in (0, 1279) and seal not in case["seals"])
        ):
            raise ValueError("bad receiver")
        seals.append(seal)
        np.testing.assert_array_equal(
            sphere._codes(info), words.transpose(1, 0, 2).reshape(1280, -1)
        )
        np.testing.assert_array_equal(raw["lab"], peers)
        z = raw["lo"][:END] - raw["hi"][:END]
        if previous is None:
            previous = z, signs[:END]
        else:
            np.testing.assert_array_equal(previous[0], z)
            np.testing.assert_array_equal(previous[1], signs[:END])
        del raw, signs
    out = forecast(info, previous[0], words, peers, address, rows)
    for row in out:
        ans = int(previous[1][row["answer"] - 1, row["stations"][2]])
        if abs(ans) != 1:
            raise ValueError("missing release")
        row["sign"] = ans
    return key, dict(receipts=seals, rows=out)


def export(root):
    if packet.archive.digest(root / "manifest.json") != packet.pins()["manifest"]:
        raise ValueError("bad manifest")
    with ProcessPoolExecutor(max_workers=2) as pool:
        starts = dict(pool.map(export_one, [(root, k) for k in packet.keys()]))
    return dict(
        manifest=packet.pins()["manifest"],
        plan=packet.archive.digest(HERE / "DURATION_PLAN.md"),
        starts=starts,
    )


if __name__ == "__main__":
    print(json.dumps(export(Path(sys.argv[1])), indent=1, allow_nan=False))
