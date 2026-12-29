"""Settle the four ordinary funding choices and run the local annular routing protocols."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[1]
native = run_path(str(LAB / "acquire_mid.py"))
radial = native["radial"]
doors = (13, 41, 43, 89)
ring = (26, 30, 62, 64)
budget = (2, 4, 2, 0)


def run():
    lab = run_path(str(LAB / "read_remote.py"))
    read = lab["read"]
    fresh = read["load"](LAB / "fresh-remote-books.json.gz")
    out = {}
    for seed in (1504, 1500):
        src = fresh["sources"][str(seed)] if seed == 1504 else lab["get_source"](seed)
        cold = radial["Settlement"](
            radial["prepare"](202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        sites = {int(h): s for h, s in src["sites"].items()}
        cuts = list(radial["rims"](sites, cold.a.sink))
        region = cuts[8][0]
        assert all(h in region - cuts[7][0] for h in ring)
        for mask in range(16):
            base = radial["settle"](
                cold,
                [
                    pair[(mask >> i) & 1]
                    for i, pair in enumerate(radial["switches"](cold))
                ],
            )
            prior = native["since"](base, native["checkpoint"](cold))
            assert prior == src["modes"]["location"]["runs"][str(mask)]["words"]
            prepared = read["book"](prior)
            incoming = {
                h: [w & 7 for w in prepared.get(h, b"") if w & 7 >= 3] for h in (26, 30)
            }
            reference = (incoming[30][0], incoming[30][3])
            for name in ("local", "coreReversed", "orderErased"):
                early = []
                late = []
                for h in native["DONORS"]:
                    bit = int(base.debit[h] - base.credit[h]) - 3
                    assert bit in (0, 1)
                    fires = bool(bit) ^ (h == 4 and name == "coreReversed")
                    (early if fires else late).append(h)
                n30 = (
                    1
                    if name == "orderErased"
                    else {(5, 5): 1, (5, 4): 4}.get(reference, 0)
                )
                for h, n, b in zip(
                    ring,
                    (2 * int(len(incoming[26]) >= 6), n30, 2, 0),
                    budget,
                    strict=True,
                ):
                    early.extend([h] * n)
                    late.extend([h] * (b - n))
                bank = radial["reserve"](base, Counter([*early, *late, *doors]))
                start = native["checkpoint"](bank)
                earned = native["cohort"](bank, region, early)
                first = native["since"](bank, start)
                start = native["checkpoint"](bank)
                native["advance"](bank, doors, limit=0)
                marks = []
                for h in doors:
                    assert native["checkpoint"](bank)[h] == start[h]
                    assert bank.funding_log[h, int(start[h])][-1] == 1
                    marks.append([h, int(start[h])])
                    native["pay"](bank, array("i", [h]))
                pulses = native["since"](bank, start)
                start = native["checkpoint"](bank)
                earned.update(native["cohort"](bank, region, late))
                final = native["since"](bank, start)
                assert earned.total() == 12 and not bank.remaining
                start = native["checkpoint"](bank)
                for h, n in sorted(earned.items()):
                    native["pay"](bank, array("i", [h]) * n)
                out[f"{seed}/{mask}/{name}"] = dict(
                    early=first,
                    probes=pulses,
                    openingMarks=marks,
                    late=final,
                    tasks=native["since"](bank, start),
                )
    return out


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    result = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(result, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == result
    print(
        "Native local-timing gates, independent probes and terminal loads reproduced."
    )
