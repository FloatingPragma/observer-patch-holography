"""Measure both original launch signs on one common return guide and at one catcher."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
RETURN = run_path(str(HERE.parent / "acquire.py"))
RING, RIM, LAB, SPHERE = (RETURN[k] for k in ("RING", "RIM", "PRIOR", "S"))


def acquire(width):
    mesh, ids, stock = LAB["apparatus"](width)
    roster, cases = {}, {}
    for start in (0, 3):
        hand = np.zeros_like(mesh.hand)
        for i, u in enumerate(RING):
            step = -1 if i == start + 2 else 1
            hand[ids[u]] = SPHERE.chart(u).index(RING[(i + step) % 6])
        bank = SPHERE.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
        assert bank.settled and not (bank.credit + bank.debit).any()
        for label, grants in (("blank", []), ("0", [RING[0]]), ("3", [RING[3]])):
            cases[f"{start}/{label}"] = LAB["PROBE"]["record"](
                bank, ids, (*RING, *RIM), roster, grants
            )
    controls = {}
    for setting, doors in (
        ("capture", (0, 0, 1, 2, 0, 0)),
        ("cross", (0, 0, 0, 2, 0, 0)),
    ):
        hand = np.zeros_like(mesh.hand)
        for u, side in zip(RING, doors, strict=True):
            hand[ids[u]] = side
        cold = SPHERE.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
        for label, grants in (("blank", []), ("0", [RING[0]])):
            controls[f"{setting}/{label}"] = LAB["PROBE"]["record"](
                cold, ids, (*RING, *RIM), roster, grants
            )
    return (
        dict(ring=RING, rim=RIM, roster=roster, cases=cases),
        dict(roster=roster, cases=controls),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    data = acquire(3)
    assert data == acquire(6)
    for name, table in zip(("books.json.gz", "crossings.json.gz"), data, strict=True):
        raw = json.dumps(table, separators=(",", ":"), sort_keys=True).encode()
        path = HERE / name
        if args.record and not path.exists():
            with path.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(path.read_bytes())
    print("Reacquired both sources and the dark controls on both guides and collars.")
