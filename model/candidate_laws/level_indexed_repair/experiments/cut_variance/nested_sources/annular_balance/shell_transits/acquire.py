"""Reopen three bounded shells to complete paid boundary turns."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def run(ann):
    cut = ann.parents[1]
    k = run_path(str(cut / "acquire.py"))
    reader = run_path(str(HERE / "read.py"))
    sites, regions = reader["domains"](ann)
    rig = run_path(
        str(
            cut.parents[1]
            / "experiments/transverse_survey/reciprocal_beams/boundary_range/six_receivers/acquire_modes.py"
        )
    )
    old = reader["load"](ann / "books.json.gz")
    arms = {}
    for seed in (1500, 1502):
        base = k["Settlement"](
            k["prepare"](202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        for mask in (5, 7):
            bystanders = [h for i, h in enumerate((9, 4, 6)) if mask & (1 << i)]
            for donor in (0, 3):
                s = k["settle"](base, [donor, *bystanders])
                assert (
                    k["paid_words"](base, s)
                    == old[str(seed)]["arms"][f"{mask}/{donor}"]
                )
                assert (s.stock[s.a.active] == 1).all()
                captured = {}
                for name, region in regions.items():
                    gates = sorted(
                        {v for u in region for v in sites[u]["near"] if v not in region}
                    )
                    for order in ("ascending", "descending"):
                        sequence = gates if order == "ascending" else gates[::-1]
                        funds = {g: 3 for g in sequence}
                        bank = k["reserve"](s, funds)
                        mark = rig["checkpoint"](bank)
                        k["advance_reserved"](bank, funds, limit=0)
                        assert all(
                            bank.funding_log[g, int(mark[g])][-1] == 3 for g in funds
                        )
                        rig["move"](bank, funds, ring=region)
                        words = k["paid_words"](s, bank)
                        assert all(bank.stock[u] == 1 for u in region)
                        assert all(bank.hand[u] == s.hand[u] for u in region)
                        captured[f"{name}/{order}"] = words
                involved = {int(h) for book in captured.values() for h in book}
                arms[f"{seed}/{mask}/{donor}"] = dict(
                    credits={str(h): int(s.credit[h]) for h in involved},
                    ordinals={str(h): s.sent[h].tolist() for h in involved},
                    records=captured,
                )
        print("Acquired", seed, flush=True)
    return arms


if __name__ == "__main__":
    a = ArgumentParser(description=__doc__)
    a.add_argument("--area", type=Path)
    a.add_argument("--record", action="store_true")
    o = a.parse_args()
    if not __debug__:
        a.error("Enable assertions.")
    ann = o.area or next(p for p in HERE.parents if p.name == "annular_balance")
    raw = json.dumps(run(ann.resolve()), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if o.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Verified all 48 three-unit boundary-turn windows.")
