"""Prepare two same-sign sources and read bilateral payments and independent prices."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
old = runpy.run_path(str(HERE.parents[1] / "charge" / "transfer" / "acquire.py"))
physical, assemble, record, prices = (
    old[k] for k in ("physical", "assemble", "record", "prices")
)
HUBS = (32676887, 32670721)


def fixture(h, role):
    ring = physical.chart(h)
    c, a, b = (ring[(role + j) % 3] for j in range(3))
    m, n = (physical.chart(v)[(physical.chart(v).index(h) + 1) % 3] for v in (a, b))
    assert len({h, c, a, b, m, n}) == 6
    return h, c, a, b, m, n


def opening(width, priority, sites, setting, standard=None):
    h, c, a, b, m, n = sites
    mesh, ids, _ = assemble(width, priority, False)
    stock, hand = np.zeros_like(mesh.stock), np.zeros_like(mesh.hand)
    if standard is None:
        residents = {h, a, b} if setting.startswith("vacant") else {h, c, a, b}
        for v in residents:
            stock[ids[v]] = 1
    targets = {h: c, c: h, a: m if setting == "preset-B" else h, b: h}
    for v, target in targets.items():
        hand[ids[v]] = physical.chart(v).index(target)
        assert mesh.near[ids[v], hand[ids[v]]] == ids[target]
    cold = physical.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    if standard is not None:
        deposits = [ids[v] for v in (c, m, n) for _ in range(standard)]
        bank = physical.reserve(cold, deposits)
        physical.advance_reserved(bank, deposits, limit=0)
        return bank, ids
    return cold, ids


def run(width):
    rosters, cases, references = [{}, {}], {}, {}
    for h in HUBS:
        for role in range(3):
            sites = fixture(h, role)
            _, c, a, b, m, n = sites
            for priority, roster in enumerate(rosters):
                key = f"{h}/{role}/{priority}"
                for holding in (0, 1, 2):
                    bank, ids = opening(
                        width, priority, sites, "blank", standard=holding
                    )
                    references[f"{key}/{holding}"] = prices(
                        bank, ids, (c, m, n), roster, through_cost=True
                    )
                for setting, grants in (
                    ("blank", []),
                    ("A", [a]),
                    ("B", [b]),
                    ("preset-B", [b]),
                    ("vacant-A", [a]),
                    ("vacant-B", [b]),
                ):
                    cold, ids = opening(width, priority, sites, setting)
                    cases[f"{key}/{setting}"] = record(cold, ids, sites, roster, grants)
    return dict(hubs=HUBS, rosters=rosters, cases=cases, standards=references)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    data = run(4)
    assert data == run(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("72 native exposures and 36 separate work standards agree at both collars.")
