"""An unchanged charged source with one, two or three waits between contacts."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
import cmath

import numpy as np
from scipy.linalg import expm

from . import calibrate, complete
from ...dynamics import Sector
from ...runner import check

HERE = Path(__file__).parent
A, B, H, C, D = 3361, 3363, 3372, 3375, 3366
LINKS = ((A, B), (A, H), (H, C), (H, D))
LABEL = {A: 5, B: 0, H: 4, C: 1, D: 0}
TREES = {"original": (), "colour": (C,), "vacant": (D,), "both": (C, D)}


def acquire(level, source, archive):
    """Re-read the small material window and first journal block."""
    base = archive / f"level{level}"
    assert (
        complete.digest(base / "manifest.json")
        == source["manifest_sha256"]
        == complete.PINS[level]
    )
    meta = json.loads((base / "manifest.json").read_bytes())
    receipt = base / f"level{level}-observer0.json"
    assert (
        complete.digest(receipt)
        == meta["files"][f"level{level}/" + receipt.name]["sha256"]
    )
    center = json.loads(receipt.read_bytes())
    journal = base / center["journal"]
    assert (
        complete.digest(journal)
        == center["journal_file_sha256"]
        == source["journal_sha256"]
    )
    k, v, flags = next(complete.packed_blocks(journal, source["origins"]))
    window = source["segments"][0]
    assert window["first"] == 0 and window["stop_exclusive"] == complete.WIDTH
    columns = []
    for name, dtype, n in complete.follow.FILES[1:-1]:
        z = np.memmap(
            base / "material" / name, dtype=dtype, mode="r", shape=(complete.WIDTH, n)
        )
        assert sha256(z.tobytes()).hexdigest() == window["prefix_sha256"][name]
        columns.append(z)
    r, e, adj, ports, rev = columns
    records = {}
    for i in LABEL:
        j = k.searchsorted(i)
        assert k[j] == i and int(flags[j]) % 4 == int(r[i, 0]) and r[i, 47] == 1
        records[str(i)] = dict(
            arrival=[int(v[j]), int(flags[j]) // 4, int(r[i, 0])],
            settled=int(r[i, 1]),
            thirds=int(e[i, 6]),
            source=[c[i].tolist() for c in columns],
        )
    contacts = []
    for i, j in LINKS:
        x = int(np.flatnonzero(adj[i] == j).item())
        y = int(rev[i, x])
        assert adj[j, y] == i and rev[j, y] == x
        assert r[i, 7] >> x & 1 and r[j, 7] >> y & 1
        a, b = int(r[i, 4 + x]), int(r[j, 4 + y])
        assert (a & 3) == (b >> 2 & 3) and (b & 3) == (a >> 2 & 3)
        assert a >> 4 == b >> 4 == int((i, j) == (A, H))
        rank = int(r[i, 8 + x * 2]) + 256 * int(r[i, 9 + x * 2])
        assert rank == int(r[j, 8 + y * 2]) + 256 * int(r[j, 9 + y * 2]) > 0
        assert int(e[i, x]) == -int(e[j, y])
        contacts.append(
            dict(
                ends=[i, j],
                slots=[x, y],
                ports=[int(ports[i, x]), int(ports[j, y])],
                priority=rank,
                write=int(e[i, x]),
            )
        )
    return dict(
        level=level,
        manifest_sha256=source["manifest_sha256"],
        journal_sha256=source["journal_sha256"],
        records=records,
        contacts=contacts,
    )


def actual(contacts, arms, ref, gain):
    links = [c for c in contacts if c["ends"][1] in (B, H) + arms]
    edges = [tuple(c["ends"]) for c in links]
    flux = [c["write"] for c in links]
    flux[0] += ref
    s = Sector(edges, {i: LABEL[i] for edge in edges for i in edge}, flux)
    assert s.layers == tuple((i,) for i in range(len(edges)))
    v = s.launch()
    for j, layer in enumerate(s.layers):
        h = s._generator(layer)
        if edges[j] == (H, C):
            # Diagnostic rival. Increase only the A–B electric price on this wait.
            h = h + (gain - 1) * np.diag(np.array(s.fluxes)[:, 0] ** 2 / 108)
        v = expm(-1j * h) @ v
    u = expm(-1j * s._generator(s.layers[0])) @ v
    w = np.asarray(s.words)
    o = float(sum(abs(v - v[s.swaps[0]]) ** 2) / 4)
    p = float(sum(abs(u[w[:, s.owners.index(B)] == 5]) ** 2))
    change = {
        str(i): float(sum(abs(v[w[:, s.owners.index(i)] != LABEL[i]]) ** 2))
        for i in arms
    }
    return dict(odd=o, lower=p, changed=change)


def read(receipts):
    src = (HERE / "calibrate.json").read_bytes()
    active = json.loads(src)["experiments"]
    compact = json.loads((HERE / "complete.json").read_bytes())["spheres"]
    for source, deposit in zip(compact, receipts, strict=True):
        assert source["level"] == deposit["level"]
        assert (
            source["manifest_sha256"]
            == deposit["manifest_sha256"]
            == complete.PINS[source["level"]]
        )
        assert source["journal_sha256"] == deposit["journal_sha256"]
        contacts = deposit["contacts"]
        assert [tuple(c["ends"]) for c in contacts] == list(LINKS)
        assert [c["priority"] for c in contacts] == [3, 8, 41, 42]
        assert [c["write"] for c in contacts] == [0, -3, 0, 0]
        rows = deposit["records"]
        assert [rows[str(i)]["settled"] for i in LABEL] == [1, 0, 1, 1, 0]
        assert [rows[str(i)]["thirds"] for i in LABEL] == [-3, 0, 0, 1, 0]
        for i in LABEL:
            rec = rows[str(i)]
            assert rec["source"] == receipts[0]["records"][str(i)]["source"]
        case = source["segments"][0]["cases"][1]
        assert case["archived"]["owners"] == [A, H, B]
        assert [rows[str(i)]["arrival"] for i in [A, H, B]] == case["arrival"]
        assert contacts == receipts[0]["contacts"]
    runs = {}
    for gain, mode in ((1, "registered"), (1.1, "changed")):
        trees = {}
        y = {}
        for name, arms in TREES.items():
            observations = []
            z = []
            m = 1 + len(arms)
            for ref in (0, -1):
                fit = active[f"-3,{ref}"]
                r, t, base = calibrate.model(fit["active_AB"], fit["active_AH"])
                unit = complex(*fit["registered"]["coherence"])
                power = unit**m
                predicted = [0.5 - (r * power).real, base + 2 * (t * power).real]
                data = actual(contacts, arms, ref, gain)
                o, p = data["odd"], data["lower"]
                if mode == "registered" or C not in arms:
                    np.testing.assert_allclose([o, p], predicted, rtol=0, atol=1e-12)
                current = calibrate.recover(o, p, r, t, base)
                z.append(current)
                observations.append(
                    dict(
                        reference=ref,
                        predicted=predicted,
                        **data,
                        coherence=[current.real, current.imag],
                    )
                )
            y[name] = z[0] * z[1].conjugate()
            trees[name] = dict(waits=m, observations=observations)
        increments = {}
        for first, last in (
            ("original", "colour"),
            ("original", "vacant"),
            ("colour", "both"),
            ("vacant", "both"),
        ):
            result = -cmath.phase(y[last] * y[first].conjugate()) / 6
            increments[first + " to " + last] = result
        runs[mode] = dict(trees=trees, increments=increments)
    return dict(
        calibration_sha256=sha256(src).hexdigest(), receipts=receipts, runs=runs
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument(
        "--archive", type=Path, help="Recheck the three complete primary archives"
    )
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    if not __debug__ or (args.write and not args.archive):
        cli.error("Enable assertions and supply the archive when recording")
    file = HERE / "wait_tree.json"
    if args.archive:
        sources = json.loads((HERE / "complete.json").read_bytes())["spheres"]
        receipts = [
            acquire(source["level"], source, args.archive) for source in sources
        ]
    else:
        receipts = json.loads(file.read_bytes())["receipts"]
    data = read(receipts)
    if args.write:
        file.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    check(data, json.loads(file.read_bytes()))
    for k, run in data["runs"].items():
        print(k, run["increments"])
