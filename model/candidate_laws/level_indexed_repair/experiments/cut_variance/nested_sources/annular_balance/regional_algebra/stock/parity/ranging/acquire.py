"""Mount three addressed return rays on the 1525 settled histories."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ANN = HERE.parents[3]


def measure(s, law, pay, path, ticker, mode):
    funds = dict.fromkeys(path, 6)
    funds[ticker] = 150
    shot = law["reserve"](s, funds)
    law["advance_reserved"](shot, funds, limit=0)
    full = [*path, *reversed(path[:-1])]
    pos = 0
    lane = 0
    after_hold = 0
    stopped = False
    issued = []
    while pos < len(full) - 1:
        if lane == ticker % 2:
            before = int(shot.credit[0])
            pay(shot, array("i", [ticker] * 3))
            assert shot.credit[0] == before + 1
            if stopped:
                after_hold += 1
                if after_hold == 3:
                    break
        u, v = full[pos : pos + 2]
        if not stopped and u % 2 == lane:
            port = list(shot.near[u]).index(v)
            required = (port - int(shot.hand[u])) % 3 + 1
            issue = min(required, 3 if mode == "fast" else 1)
            pay(shot, array("i", [u] * issue))
            if issue == required:
                assert int(shot.words(v)[-1]) & 7 == 3 + list(shot.priority[v]).index(u)
                issued.append([u, port, int(shot.sent[u, port])])
                pos += 1
                stopped = mode == "stopped" and pos == len(path) - 1
        lane = 1 - lane
    assert len(issued) == (len(path) - 1 if stopped else 2 * (len(path) - 1))
    return {"tagged": issued, "words": law["paid_words"](s, shot)}


def run():
    cut = ANN.parents[1]
    law = run_path(str(cut / "acquire.py"))
    pay = run_path(str(cut / "source_telemetry/held_work/measure.py"))["pay"]
    reader = run_path(str(HERE / "read.py"))
    load = reader["load"]
    source = load(HERE.parent / "fresh/books.json.gz")["1525"]["arms"]
    geo = load(cut / "books-202-1500.json.gz")
    sites = {int(h): t for h, t in geo["sites"].items()}
    rays = reader["rays"](sites)
    doors = sites[0]["near"]
    warm = law["Settlement"](
        law["prepare"](202, seed=1525, stock=4, reverse_priority=True)
    ).advance()
    result = {}
    for mask in range(8):
        for donor in (0, 3):
            bank = law["settle"](
                warm, [donor, *(h for i, h in enumerate((9, 4, 6)) if mask & (1 << i))]
            )
            key = f"{mask}/{donor}"
            assert law["paid_words"](warm, bank) == source[key]["source"]
            cases = {}
            for direction, ray in enumerate(rays):
                ticker = doors[(direction + 1) % 3]
                assert ticker not in ray
                for radius in (3, 4, 5):
                    for mode in ("paced", "fast", "stopped"):
                        cases[f"{direction}/{radius}/{mode}"] = measure(
                            bank, law, pay, ray[: radius + 1], ticker, mode
                        )
            touched = {int(h) for row in cases.values() for h in row["words"]}
            starts = {}
            for h in touched:
                cnt = Counter(w & 7 for w in map(int, bank.words(h)))
                starts[str(h)] = dict(
                    credit=int(bank.credit[h]), counts=[cnt[i] for i in range(6)]
                )
            result[key] = dict(starts=starts, cases=cases)
        print("Settled mask", mask, flush=True)
    return result


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    o = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    blob = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if o.record:
        dest.write_bytes(gzip.compress(blob, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == blob
    print("Verified all 432 native directed, speed-control and blocked-marker windows.")
