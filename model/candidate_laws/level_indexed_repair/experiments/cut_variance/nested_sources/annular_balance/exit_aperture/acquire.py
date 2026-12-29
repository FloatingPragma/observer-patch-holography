"""Measure native first exits and three-unit boundary emitters on the same 32 source banks."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent


def run(ann):
    meter = run_path(str(HERE / "read.py"))
    cut = ann.parents[1]
    k = run_path(str(cut / "acquire.py"))
    sites, balls = meter["apparatus"](ann)
    former = meter["load"](ann / "books.json.gz")
    opening = {}
    evidence = {}
    for seed in (1500, 1502):
        bank = k["Settlement"](
            k["prepare"](202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        assert np.all(bank.mask[bank.a.active] == 31)
        opening[str(seed)] = dict(
            initialHands=bank.hand.tolist(), sink=int(bank.a.sink)
        )
        for b in range(8):
            for donor in (0, 3):
                bystanders = [h for i, h in enumerate((9, 4, 6)) if (b >> i) & 1]
                s = k["settle"](bank, [donor, *bystanders])
                if b in (5, 7):
                    first_lane = (b == 7) if seed == 1500 else (donor == 3)
                    assert int(s.progress[0] % 2) == first_lane
                words = k["paid_words"](bank, s)
                assert words == former[str(seed)]["arms"][f"{b}/{donor}"]
                assert np.all(s.stock[s.a.active] == 1) and np.all(
                    s.mask[s.a.active] == 31
                )
                start_hands = s.hand.tolist()
                tests = {}
                for h in sorted(balls[3][0]):
                    path = meter["exit_trace"](h, start_hands, sites, balls[5][0])
                    shot = k["reserve"](s, [h])
                    wait = int(s.progress[0] % 2 != h % 2)
                    k["advance_reserved"](shot, [h], limit=len(path) + wait)
                    assert int(shot.stock[path[-1][1]]) == 2
                    assert np.sum(shot.stock[shot.a.active] - 1) == 1
                    fresh = k["paid_words"](s, shot)
                    assert sum(
                        sum((w & 7) < 3 for w in bytes.fromhex(v))
                        for v in fresh.values()
                    ) == len(path)
                    tests[h] = fresh
                turns = {}
                for r in (3, 4, 5):
                    ball, edges = balls[r]
                    emitters = sorted({h for h, _ in edges})
                    assert all(h % 2 == emitters[0] % 2 for h in emitters)
                    grants = {h: 3 for h in emitters}
                    shot = k["reserve"](s, grants)
                    k["advance_reserved"](
                        shot,
                        grants,
                        limit=1 + int(s.progress[0] % 2 != emitters[0] % 2),
                    )
                    fresh = k["paid_words"](s, shot)
                    # Same-lane issuers cannot interact before their three issues finish.
                    assert all(len(bytes.fromhex(fresh[str(h)])) == 3 for h in emitters)
                    assert sum(
                        sum((w & 7) < 3 for w in bytes.fromhex(v))
                        for v in fresh.values()
                    ) == 3 * len(grants)
                    turns[r] = fresh
                evidence[f"{seed}/{b}/{donor}"] = dict(walks=tests, turns=turns)
            print(seed, b, flush=True)
    return {"openings": opening, "cases": evidence}


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--area", type=Path)
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    ann = a.area or next(p for p in HERE.parents if p.name == "annular_balance")
    data = json.dumps(
        run(ann.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    out = HERE / "probe-books.json.gz"
    if a.record:
        out.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(out.read_bytes()) == data
    print(
        "Verified 640 ordinary first-exit flights and 96 separately funded rim calibrations."
    )
