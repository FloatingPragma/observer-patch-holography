"""Replay a six-contact ambiguity in the incoming field on one strict opening."""

import argparse
from hashlib import sha256
import json
from math import hypot
from pathlib import Path
from struct import Struct

import numpy as np

from ....reciprocal_seam.electric import repair_terms
from ...dynamics import PHASE_DENOMINATOR, RATE, Sector
from ...runner import check
from ..slice202.census import digest
from .eligible import BASE, PIN, require

OUT = Path(__file__).with_suffix(".json")
RUN = "level202-r13952"
MOUNT = (
    Path(
        "/Volumes/My Passport/OPH Universes/Reciprocal Seam v4/"
        "20261213-v4-r13952-01/observations"
    )
    / RUN
)
ROWS = (71659830, 71659798, 71659801, 71659799, 71659832, 71659833)
SAMPLE = "571bbfa9968f35c90c4c5a3cc33472fcaf8dddad94e7a6db5828257dcb77d9ff"
FORMATS = {
    "keys.u64": "<Q",
    "core-mask.u8": "B",
    "rows.u8": "48B",
    "neighbors.u32": "<3I",
    "reverse.u8": "3B",
    "electric.i8": "8b",
}


def read(root=None, full=False):
    path = root or BASE / "receipts" / RUN
    manifest = (path / "manifest.json").read_bytes()
    require(sha256(manifest).hexdigest() == PIN, "slice manifest")
    files = json.loads(manifest)["files"]
    summary = (path / "material/electric-summary.json").read_bytes()
    require(
        sha256(summary).hexdigest()
        == files[RUN + "/material/electric-summary.json"]["sha256"],
        "electric summary",
    )
    meta = json.loads(summary)
    kernel = BASE.parents[2] / "reciprocal_seam/coupled/electric_run.cpp"
    require(digest(kernel) == meta["producer_sha256"], "electric producer")
    if root is None:
        raw = json.loads(OUT.read_text())["bytes_by_file"]
    else:
        raw = {}
        for name, fmt in FORMATS.items():
            file = path / "material" / name
            entry = files[RUN + "/material/" + name]
            require(file.stat().st_size == entry["bytes"], name)
            if full:
                require(digest(file) == entry["sha256"], name)
            data = bytearray()
            size = Struct(fmt).size
            with file.open("rb") as f:
                for i in ROWS:
                    f.seek(size * i)
                    data.extend(f.read(size))
            raw[name] = data.hex()
    return meta, raw


def contacts(raw):
    blocks = [bytes.fromhex(raw[k]) for k in FORMATS]
    require(sha256(b"".join(blocks)).hexdigest() == SAMPLE, "six source records")
    keys, core, r, peer, back, e = (
        list(Struct(fmt).iter_unpack(data))
        for fmt, data in zip(FORMATS.values(), blocks, strict=True)
    )
    names = [k for (k,) in keys]
    example = json.loads((BASE / "long_13952.json").read_bytes())["examples"][0]
    require([names[1], names[0], names[2]] == example["owners"], "catalogue witness")
    result = []
    for i, row in enumerate(ROWS):
        j = (i + 1) % len(ROWS)
        s = peer[i].index(ROWS[j])
        t = back[i][s]
        require(core[i] == (1,) and r[i][47] == 1, "reporting core")
        require(peer[j][t] == row and back[j][t] == s, "opposite gateway")
        require(r[i][7] & (1 << s) and r[j][7] & (1 << t), "enrolment")
        x, y = r[i][4 + s], r[j][4 + t]
        require(x >> 4 == y >> 4 == int(i == 0), "one strict and five quiet")
        require((x & 3, (x >> 2) & 3) == ((y >> 2) & 3, y & 3), "paired loads")
        require(r[i][8 + 2 * s : 10 + 2 * s] == r[j][8 + 2 * t : 10 + 2 * t], "rank")
        delta = e[i][s]
        require(delta == -e[j][t] == (3 if i == 0 else 0), "sharp transfer")
        require(sum(v for v in e[i][:3] if v != -128) == e[i][6] - e[i][5], "charge")
        booked = e[i][7] == s
        require(booked == (e[j][7] == t), "paired booking")
        if booked:
            require(
                e[i][3] == -e[j][3] == delta + e[j][6] - e[i][6]
                and e[i][4] == -e[j][4] == delta,
                "idle return",
            )
        result.append(
            dict(
                start=names[i],
                stop=names[j],
                slots=[s, t],
                primary=delta,
                settled_charge=e[i][6],
                idle=list(e[i][3:5]) if booked else None,
            )
        )
    require((r[0][0], r[1][0], e[0][6], e[1][6]) == (2, 0, 0, -3), "D to vacancy")
    require(result[1]["idle"] == [3, 0], "A to B")
    return result


def divergence(x):
    return x - np.roll(x, 1)


def trial(loop, f):
    # Add a circulation to the six oriented links. Hold all other fields fixed.
    before = np.full(len(loop), f)
    writes = np.array([x["primary"] for x in loop])
    after = before + writes
    require(divergence(before) == 0, "circulation")
    require(divergence(after) == divergence(writes), "change of divergence")
    for i, link in enumerate(loop):
        if link["idle"]:
            q = link["settled_charge"]
            r = loop[(i + 1) % len(loop)]["settled_charge"]
            out = after[i] + r - q
            reset = out + q - r
            require([out - before[i], reset - before[i]] == link["idle"], "reset")

    # Stop the idle experiment. On other copies release only H to A.
    contact = Sector(((0, 1),), {0: 5, 1: 4}, (f,))
    require(contact.fluxes == ((f,), (f + 3,)), "two openings")
    columns = np.zeros((2, 2))
    for term in repair_terms(6, 0, f):
        i = contact.words.index((term.left, term.right))
        require(contact.fluxes[i] == (term.flux,), "strict joint write")
        columns[term.collar[0], i] = float(term.amplitude)
    require(np.array_equal(columns[0], columns[1]), "both collar copies")
    odd = columns[0] / np.linalg.norm(columns[0])
    require(np.allclose(odd[::-1], -odd), "coherent sign")
    h = contact.hamiltonian
    low, high = np.linalg.eigvalsh(h)
    d = (6 * f + 9) / (2 * PHASE_DENOMINATOR)
    w = hypot(RATE, d)
    prices = np.diag(h) - low
    require(np.allclose(prices, [w - d, w + d], atol=2e-12, rtol=0), "sharp prices")
    p = float(abs(contact.evolve(1, [0, 1])[0]) ** 2)
    return dict(
        supplied_f=f,
        electric_change=float((after @ after - before @ before) / PHASE_DENOMINATOR),
        isolated_gap=float(high - low),
        zero_excess=float(prices[0]),
        plus_three_excess=float(prices[1]),
        intact_excess=float(odd @ h @ odd - low),
        sharp_spread=float(np.linalg.norm((h - h[1, 1] * np.eye(2))[:, 1])),
        lower_at_H_after_one=p,
        H_charge_variance=9 * p * (1 - p),
    )


def run(root=None, full=False):
    meta, raw = read(root, full)
    loop = contacts(raw)
    return dict(
        release=meta["release"],
        seed=meta["seed"],
        shot=meta["shot"],
        manifest_sha256=PIN,
        reference=meta["reference"],
        rows=list(ROWS),
        bytes_by_file=raw,
        sample_sha256=SAMPLE,
        contacts=loop,
        isolated_trials=[trial(loop, f) for f in (-108, 0, 108)],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", nargs="?", type=Path, const=MOUNT)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if (args.write or args.full) and args.mounted is None:
        parser.error("--full and --write require --mounted")
    record = run(args.mounted, args.full)
    if args.write:
        OUT.write_text(json.dumps(record, indent=2) + "\n")
    check(record, json.loads(OUT.read_text()))
    print(OUT.name, "verified")
