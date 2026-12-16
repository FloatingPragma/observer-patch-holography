"""Matched Level 202 sharp settlement and the separate idle bookings."""

from hashlib import sha256
import json
from pathlib import Path
from struct import pack
import sys

import numpy as np

from ....reciprocal_seam import electric
from ..row_27 import rail_match as rail

OUT = Path(__file__).with_suffix(".json")
COUPLED = Path(electric.__file__).parent / "coupled"
ABSENT = -128
FIELDS = "primary_slot_0 primary_slot_1 primary_slot_2 booked_idle_outward booked_idle_returned initial_charge settled_charge booked_slot".split()


def extract(path, meta):
    """Read the two small metadata files and the eleven rows, not full arrays."""
    raw = path.read_bytes()
    m = json.loads(raw)
    run = m["run"]
    assert sha256(raw).hexdigest() == meta["runs"][run]
    assert (m["release"], m["seed"]) == (meta["release"], meta["seed"])
    root = path.parent / "material"
    files = {
        Path(k).name: v
        for k, v in m["files"].items()
        if k.startswith(run + "/material/")
    }

    def metadata(name):
        raw = (root / name).read_bytes()
        assert sha256(raw).hexdigest() == files[name]["sha256"]
        return json.loads(raw)

    summary = metadata("electric-summary.json")
    geom = metadata("geometry.json")
    assert geom["level"] == 202 and summary["owners"] == geom["owners"] == m["owners"]
    for kernel, key in [
        ("coupled_run.cpp", "native_kernel_sha256"),
        ("electric_run.cpp", "electric_kernel_sha256"),
    ]:
        assert sha256((COUPLED / kernel).read_bytes()).hexdigest() == m[key]
    assert summary["producer_sha256"] == m["electric_kernel_sha256"]
    assert summary["fields"] == FIELDS and summary["missing_i8"] == ABSENT
    assert summary["release"] == m["release"] and summary["seed"] == m["seed"]
    assert summary["shot"] == meta["shot"] and summary["unit"] == "e/3"
    assert summary["charge_thirds"] == list(electric.CHARGE_THIRDS)
    assert summary["electric_sha256"] == files["electric.i8"]["sha256"]
    for name, digest in summary["input_sha256"].items():
        assert digest == files[name]["sha256"]

    hashes = {}

    def table(name, dtype, width):
        f = root / name
        hashes[name] = files[name]["sha256"]
        assert (
            f.stat().st_size
            == files[name]["bytes"]
            == m["owners"] * width * np.dtype(dtype).itemsize
        )
        return np.memmap(f, dtype=dtype, mode="r", shape=(m["owners"], width))

    keys = table("keys.u64", "<u8", 1)[:, 0]
    homes = np.array([meta["homes"][a] for a in rail.NAMES], dtype="<u8")
    ix = np.searchsorted(keys, homes)
    assert np.array_equal(keys[ix], homes)
    assert (table("core-mask.u8", "u1", 1)[ix] == 1).all()
    rows = table("rows.u8", "u1", 48)[ix]
    assert (rows[:, 47] == 1).all()
    bank = dict(
        neighbours=keys[table("neighbors.u32", "<u4", 3)[ix]].tolist(),
        ports=table("ports.u8", "u1", 3)[ix].tolist(),
        reverse=table("reverse.u8", "u1", 3)[ix].tolist(),
        primary=rows[:, :14].tolist(),
        terminal=rows[:, 22:24].tolist(),
        electric=table("electric.i8", "i1", 8)[ix].astype(int).tolist(),
        address_base=geom["address_base"],
        centre=geom["center"],
        **{
            k: summary[k] for k in ("fields", "reference", "stock_read", "booking_read")
        },
    )
    return (
        run,
        dict(
            indices=ix.tolist(),
            manifest=meta["runs"][run],
            tables=hashes,
            summary=files["electric-summary.json"]["sha256"],
        ),
        bank,
    )


def stock_charge(key, seed, shot):
    """Replay the archive producer's charge draw for an original single."""
    trial = 0
    while True:
        val = sha256(
            b"reciprocal-seam-electric-stock\0" + pack("<4Q", seed, shot, key, trial)
        ).digest()[0]
        if val < 255:
            return electric.CHARGE_THIRDS[1 + val % 5]
        trial += 1


def report(paths=()):
    meta = json.loads(rail.FACES.read_text())
    guide = [meta["homes"][k] for k in rail.NAMES]
    if paths:
        runs, bank = {}, None
        for path in paths:
            run, source, fresh = extract(path, meta)
            if runs:
                assert fresh == bank
            runs[run] = source
            bank = fresh
    else:
        saved = json.loads(OUT.read_text())
        runs, bank = saved["runs"], saved["bank"]
    assert {k: v["manifest"] for k, v in runs.items()} == meta["runs"]
    assert bank["fields"] == FIELDS
    rows, elec = bank["primary"], bank["electric"]
    q = [e[6] for e in elec]
    types = []
    for i, (x, e) in enumerate(zip(rows, elec, strict=True)):
        assert x[1] in (0, 1)
        initial = (
            stock_charge(guide[i], meta["seed"], meta["shot"])
            if x[0] == 1
            else {0: 0, 2: -3}[x[0]]
        )
        assert initial == e[5] and q[i] - initial == sum(
            v for v in e[:3] if v != ABSENT
        )
        assert (q[i], x[1]) in {(0, 0), (0, 1), (1, 1), (-3, 1)}
        types.append({0: 4, 1: 1, -3: 5}[q[i]] if x[1] else 0)
    edges = []
    for i, j, p, t, h in json.loads(rail.OUT.read_text())["edges"]:
        name = rail.NAMES[i] + rail.NAMES[j]
        a, b = (
            bank["neighbours"][i].index(guide[j]),
            bank["neighbours"][j].index(guide[i]),
        )
        for u, v, s, port in [(i, b, a, p), (j, a, b, t)]:
            assert bank["ports"][u][s] == port and bank["reverse"][u][s] == v
            assert (
                rows[u][7] & (1 << s)
                and rows[u][8 + 2 * s] + 256 * rows[u][9 + 2 * s] == h
            )
        f, g = rows[i][4 + a], rows[j][4 + b]
        assert (f >> 4, f & 3, (f >> 2) & 3) == (g >> 4, (g >> 2) & 3, g & 3)
        assert f >> 4 == int(name == "BC")
        assert elec[i][a] == -elec[j][b] == 0
        pulse = q[j] - q[i]
        assert electric.swap_term(types[i], types[j]).flux == pulse
        edge = dict(
            name=name,
            slots=[a, b],
            ports=[p, t],
            priority=h,
            receipts=[f, g],
            primary_change=elec[i][a],
            settled_swap_if_applied=pulse,
        )
        if elec[i][7] == a:
            assert elec[j][7] == b and bank["terminal"][j] == [1, b]
            assert elec[i][3:5] == [pulse, 0] and elec[j][3:5] == [-pulse, 0]
            edge["idle"] = dict(
                issuer=rail.NAMES[j], outward=elec[i][3], returned=elec[i][4]
            )
        else:
            assert elec[j][7] != b
        edges.append(edge)
    return dict(
        release=meta["release"],
        seed=meta["seed"],
        shot=meta["shot"],
        order=rail.NAMES,
        guide=guide,
        settled_charge=q,
        types=types,
        edges=edges,
        runs=runs,
        bank=bank,
    )


if __name__ == "__main__":
    result = report([Path(s) for s in sys.argv[1:]])
    if OUT.exists():
        assert result == json.loads(OUT.read_text())
    else:
        OUT.write_text(json.dumps(result, indent=1) + "\n")
