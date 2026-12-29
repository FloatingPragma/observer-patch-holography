"""Switch two source timings independently on copies of the same prepared bank."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
gate = run_path(str(HERE.parent / "acquire.py"))
native, radial = gate["native"], gate["radial"]
doors, ring, budget = gate["doors"], gate["ring"], gate["budget"]
arms = ("baseline", "core", "annulus", "both", "coreReversed", "bothReversed")


def observe(base, region, early, late):
    bank = radial["reserve"](base, Counter([*early, *late, *doors]))
    start = native["checkpoint"](bank)
    earned = native["cohort"](bank, region, early)
    early_book = native["since"](bank, start)

    start = native["checkpoint"](bank)
    native["advance"](bank, doors, limit=0)
    marks = []
    for home in doors:
        assert native["checkpoint"](bank)[home] == start[home]
        assert bank.funding_log[home, int(start[home])][-1] == 1
        marks.append([home, int(start[home])])
        native["pay"](bank, array("i", [home]))
    probes = native["since"](bank, start)

    start = native["checkpoint"](bank)
    earned.update(native["cohort"](bank, region, late))
    late_book = native["since"](bank, start)
    assert earned.total() == 12 and not bank.remaining
    start = native["checkpoint"](bank)
    for home, count in sorted(earned.items()):
        native["pay"](bank, array("i", [home]) * count)
    return dict(
        early=early_book,
        probes=probes,
        openingMarks=marks,
        late=late_book,
        tasks=native["since"](bank, start),
    )


def run():
    lab = run_path(str(gate["LAB"] / "read_remote.py"))
    read = lab["read"]
    fresh = read["load"](gate["LAB"] / "fresh-remote-books.json.gz")
    original = read["load"](HERE.parent / "books.json.gz")
    out = {}
    for seed in (1504, 1500):
        src = fresh["sources"][str(seed)] if seed == 1504 else lab["get_source"](seed)
        cold = radial["Settlement"](
            radial["prepare"](202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        sites = {int(h): s for h, s in src["sites"].items()}
        cuts = list(radial["rims"](sites, cold.a.sink))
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
            words = read["book"](prior)
            incoming = {
                h: [w & 7 for w in words.get(h, b"") if w & 7 >= 3] for h in (26, 30)
            }
            reference = incoming[30][0], incoming[30][3]
            active = (
                2 * int(len(incoming[26]) >= 6),
                {(5, 5): 1, (5, 4): 4}.get(reference, 0),
                2,
                0,
            )
            for arm in arms:
                early, late = [], []
                for i, h in enumerate(native["DONORS"]):
                    bit = int(base.debit[h] - base.credit[h]) - 3
                    assert bit in (0, 1)
                    enabled = arm not in ("baseline", "annulus")
                    fires = (
                        (bool(bit) ^ (h == 4 and arm.endswith("Reversed")))
                        if enabled
                        else i < 2
                    )
                    (early if fires else late).append(h)
                annular_on = arm in ("annulus", "both", "bothReversed")
                for h, grants, n in zip(ring, budget, active, strict=True):
                    early_count = n if annular_on else grants // 2
                    early.extend([h] * early_count)
                    late.extend([h] * (grants - early_count))
                history = observe(base, cuts[8][0], early, late)
                if arm in ("both", "bothReversed"):
                    old = "local" if arm == "both" else "coreReversed"
                    assert history == original[f"{seed}/{mask}/{old}"]
                out[f"{seed}/{mask}/{arm}"] = history
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("192 switched-source histories reproduced.")
