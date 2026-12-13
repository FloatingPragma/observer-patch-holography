"""Check the Collider pilot with original RER columns and an independent sparse exponential."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ..continuous_repair.law import Q, Record, build
from ..free_records.box import minimum, prefix
from ..free_records.release import graph
from ..free_records.split import EXAMPLES
from .bands import first
from .labels import choices, count, pairs

HERE = Path(__file__).resolve().parent
DATA = HERE / "pilot.json"


def actual(n, w, incoming=0):
    labels = w + (0,) * (n - len(w))
    start = Record(labels, tuple(x + incoming for x in prefix(labels)[1:]), (0,) * n)
    return build(start, tuple((i, (i + 1) % n) for i in range(n)))


def track(record, w):
    rows, k, d, h = actual(12, w)
    assert len(rows) == record["size"]
    home = []
    arc = []
    for r in rows:
        a = np.flatnonzero(r.tags)
        home.append(max(a) < len(w))
        arc.append(13 - max(np.diff(a, append=a[0] + 12)))
        if len(w) == 10:
            options = choices(tuple(r.tags[j] for j in a), tuple(r.field[j] for j in a))
            assert len(options) == 1
            ((p, j),) = options
            assert p == int(w[-1] == 5) and r.tags[a[j]] == w[-1]
    y = np.eye(1, len(rows))[0]
    z = expm_multiply(-1j * h, y, start=0, stop=16, num=17)
    assert [s["t"] for s in record["readings"]] == [0, 1, 2, 4, 8, 16]
    for f in record["readings"]:
        state = z[f["t"]]
        prob = abs(state) ** 2
        out = [
            sum(prob),
            prob @ home,
            prob @ arc,
            prob @ (np.array(arc) <= len(w) + 2),
            prob @ d,
            np.vdot(state, k @ state).real,
        ]
        target = [
            1,
            f["home"],
            f["arcMean"],
            f["compact"],
            f["electric"],
            f["exchange"],
        ]
        np.testing.assert_allclose(out, target, atol=1e-8, rtol=0)
        assert abs(record["energy"] - out[-2] - out[-1]) < 1e-8
    e, u = minimum(h)
    if len(w) == 10:
        label = ("P" if w[-1] == 5 else "N") + "@9"
        assert record["identity"] == dict(
            checked=len(rows), withPairs=[label], electric=[label]
        )
    if len(w) >= 9:
        assert abs(record["minimum"] - e) < 1e-8
    return e, u, h, np.array([r.field for r in rows], float)


def local(data):
    assert len(data["strict"]) == 12 and len(data["single"]) == 15
    for r in data["strict"]:
        rows, _, d, h = build(Record((r["a"], r["b"]), (r["r"],), (0,)), ((0, 1),))
        # Here the two coin states are compressed onto their plus direction.
        assert len(rows) == 3
        state = expm_multiply(-1j * r["t"] * h, np.array([1.0, 0, 0]))
        p = abs(state) ** 2
        f = [w.field[0] != r["r"] for w in rows]
        np.testing.assert_allclose(
            [p @ f, 1 - p[0], p @ d, h[0, 0] - p @ d],
            [r["shifted"], r["opened"], r["electric"], r["exchange"]],
            atol=1e-8,
            rtol=0,
        )
    for r in data["single"]:
        _, _, _, h = build(Record((r["a"], 0), (0,), (0,)), ((0, 1),))
        z = expm_multiply(-1j * r["t"] * h, np.array([1.0, 0]))
        np.testing.assert_allclose(
            z, np.array(r["real"]) + 1j * np.array(r["imag"]), atol=1e-8, rtol=0
        )


def fork(net, record):
    assert net.has_edge(4, 7) and net.has_edge(4, 8)
    assert record["owners"] == [4, 7, 8] and record["size"] == 25
    rows, k, d, h = build(Record((6, 0, 0), (0, 0), (0, 0)), ((0, 1), (0, 2)))
    assert len(rows) == 13
    swap = np.eye(len(rows))
    for j, w in enumerate(rows[1:], 1):
        tags = tuple({0: 0, 4: 5, 5: 4}[a] for a in w.tags)
        field = tuple(-Q[x] for x in tags[1:])
        row = rows.index(Record(tags, field, w.collars))
        swap[j, j] = 0
        swap[j, row] = 1
    assert np.array_equal(swap, swap.T)
    separate = np.array([x.tags[0] == 0 for x in rows])
    for r in record["readings"]:
        z = expm_multiply(-1j * r["t"] * h, np.eye(1, len(rows))[0])
        p = abs(z) ** 2
        odd = np.vdot(z, z - swap @ z).real / 2
        np.testing.assert_allclose(
            [1 - p[0], separate @ p, odd, d @ p, np.vdot(z, k @ z).real],
            [r["opened"], r["separated"], r["odd"], r["electric"], r["exchange"]],
            atol=1e-8,
            rtol=0,
        )


def incoming_control(w, record):
    rows, _, _, h = actual(12, w, -1)
    low, _ = minimum(h)
    assert abs(low - record["minimum"]) < 1e-8
    identity = record["identity"]
    assert identity["checked"] == len(rows)
    for r in rows:
        slots = np.flatnonzero(r.tags)
        word = tuple(r.tags[i] for i in slots)
        field = tuple(r.field[i] for i in slots)
        shifts = [i for i in range(10) if word == w[i:] + w[:i]]
        (shift,) = shifts
        bond = frozenset(
            frozenset((j - shift) % 10 for j in group) for group in pairs(w)
        )
        for m, channel in [(None, "electric"), (bond, "withPairs")]:
            options = choices(word, field, m, -1)
            names = sorted(f"{'NP'[p]}@{(j + shift) % 10}" for p, j in options)
            assert identity[channel] == [",".join(names)]


def verify(data, mounted=False):
    header, net = graph(mounted)
    assert (
        data["variant"] == "continuous_repair"
        and data["candidate"] == "reciprocal_seam_v4"
    )
    assert (
        data["manifest"] == header["manifest_sha256"]
        and str(header["seed"]) == data["seed"]
    )
    assert data["owners"] == first(net, 12) and net.has_edge(4, 7)
    assert list(Q) == data["charges"] and data["vacant"] == [0] * 5
    local(data["contact"])
    fork(net, data["fork"])
    neutral, positive = EXAMPLES
    for name, w in [
        ("nine", neutral),
        ("neutral", neutral + (4,)),
        ("positive", positive),
    ]:
        track(data["groups"][name], w)
        if len(w) == 10:
            incoming_control(w, data["shifted"][name])
    assert data["ambiguity"] == {
        mode: [count(mode, p) for p in (0, 1)]
        for mode in ["charges", "electric", "pairs", "joint"]
    }
    e, u, h, f = track(data["quartet"], (1, 5, 2, 3))
    rec = data["probe"]
    assert abs(e - rec["energy"]) < 1e-8

    # Differentiate the phase pulse analytically rather than differencing nearby launches.
    def response(w):
        v = -1j * (f[:, :w].sum(axis=1) * u)
        out = expm_multiply(-1j * rec["wait"] * h, v)
        return 2 * (u * np.real(np.exp(1j * rec["wait"] * e) * out)) @ f

    single = response(1)
    np.testing.assert_allclose(single, rec["first"], atol=1e-6, rtol=0)
    assert [r["width"] for r in rec["windows"]] == [1, 2, 3, 4, 6]
    for r in rec["windows"]:
        w = r["width"]
        value = np.mean(response(w)[:w])
        assert max(abs(value - r[k]) for k in ["direct", "predicted"]) < 1e-6


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--mounted", action="store_true")
    args = parser.parse_args()
    data = json.loads(DATA.read_text())
    if args.ldc:
        path = args.ldc / "science/reciprocal_seam_v4"
        subprocess.run(["node", str(path / "verify.mjs")], check=True)
        data = json.loads(
            subprocess.check_output(["node", str(path / "pilot.mjs"), "--json"])
        )
    verify(data, args.mounted)
    print("Collider readings agree with the independent RER replay")
