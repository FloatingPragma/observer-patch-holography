"""Reverse each annular donor's two local quotas and preserve its total funding."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SWITCH = HERE.parents[1]
switched = run_path(str(SWITCH / "acquire.py"))
gate, native, radial = (switched[n] for n in ("gate", "native", "radial"))
LAB = gate["LAB"]
lab = run_path(str(LAB / "read_remote.py"))
read = lab["read"]
ARMS = ("core", "annulus", "both", "opposite")


def series():
    fresh = read["load"](LAB / "fresh-remote-books.json.gz")
    reference = read["load"](SWITCH / "books.json.gz")
    new = {}
    for seed in (1504, 1500, 1505):
        src = lab["get_source"](seed) if seed == 1500 else fresh["sources"][str(seed)]
        cold = radial["Settlement"](
            radial["prepare"](202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        sites = {int(h): s for h, s in src["sites"].items()}
        cuts = list(radial["rims"](sites, cold.a.sink))
        ring, budget = switched["ring"], switched["budget"]
        assert set(ring) <= cuts[8][0] - cuts[7][0]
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
            word = read["book"](prior)
            receipts = {
                h: [w & 7 for w in word.get(h, b"") if (w & 7) >= 3] for h in (26, 30)
            }
            # Use the registered local gate on the new opening without a refit.
            door_pair = (receipts[30][0], receipts[30][3])
            annular = [
                2 * int(len(receipts[26]) >= 6),
                {(5, 5): 1, (5, 4): 4}.get(door_pair, 0),
                2,
                0,
            ]
            for arm in ARMS:
                early, late = [], []
                for i, h in enumerate(native["DONORS"]):
                    bit = int(base.debit[h] - base.credit[h]) - 3
                    assert bit in (0, 1)
                    fire = (i < 2) if arm == "annulus" else bool(bit)
                    (early if fire else late).append(h)
                for h, n, cap in zip(ring, annular, budget, strict=True):
                    if arm == "opposite":
                        n = cap - n
                    if arm == "core":
                        n = cap // 2
                    early.extend([h] * n)
                    late.extend([h] * (cap - n))
                output = switched["observe"](base, cuts[8][0], early, late)
                key = f"{seed}/{mask}/{arm}"
                if key in reference:
                    assert output == reference[key]
                else:
                    new[key] = output
    assert len(new) == 96
    return new


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    data = json.dumps(series(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("192 joint and component preparations, including 64 held, reproduced.")
