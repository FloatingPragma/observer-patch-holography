"""Fund donor 3 plus one optional home chosen from each clocked prior receipt."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CUT = next(p for p in HERE.parents if p.name == "cut_variance")
STOCK = HERE.parents[1]
OPTIONS = (9, 4, 6)
TRANSFERS = ((0, 1), (1, 0), (1, 2), (2, 1))


def run():
    law = run_path(str(CUT / "acquire.py"))
    pay = run_path(str(CUT / "source_telemetry/held_work/measure.py"))["pay"]
    exterior = run_path(str(STOCK / "exterior/acquire.py"))
    geo = exterior["load"](CUT / "books-202-1500.json.gz")
    sites = {int(h): s for h, s in geo["sites"].items()}
    base = law["Settlement"](
        law["prepare"](202, seed=1525, stock=4, reverse_priority=True)
    ).advance()
    old = exterior["load"](HERE.parent / "preparation/books.json.gz")
    for name, tape in old["prior"].items():
        assert base.words(int(name)).tobytes().hex() == tape
    slots = [(int(w) & 7) - 3 for w in base.words(12) if int(w) & 7 >= 3]
    touched = set()

    def shot(credit, mode="ordinary", change=None):
        slot = slots[credit - 1]
        signal = slot if change is None else change
        funds = {12: 9, 44: 3}
        sender = law["reserve"](base, funds)
        law["advance_reserved"](sender, funds, limit=0)
        repeat = 0 if mode == "held" else signal + 1
        pay(sender, array("i", [12] * (3 * repeat) + [44] * 3))
        report = law["paid_words"](base, sender)
        words = bytes.fromhex(report["27"])
        peers = []
        for w in words:
            op = w & 7
            assert op >= 3
            peers.append(sites[27]["priority"][op - 3])
        assert peers[-1] == 44 and all(h == 12 for h in peers[:-1])
        count = len(peers) - 1
        if count in (1, 2, 3):
            option = OPTIONS[(count - 1 + int(mode == "rotated")) % 3]
            grants = [3, option]
        else:
            assert count == 0
            grants = []
        del sender
        source = law["settle"](base, grants)
        assert source.settled and (source.stock[source.a.active] == 1).all()
        paid = law["paid_words"](base, source)
        survey = exterior["mount"](law, pay, sites, source, paid, "report")
        touched.update(map(int, set(report) | set(paid) | set(survey)))
        return dict(report=report, source=paid, exterior=survey)

    trials = {}
    for key, credits in (
        ("primary", range(1, 65)),
        ("offset", range(2, 65)),
        ("rotated", range(1, 64)),
        ("held", range(1, 64)),
    ):
        trials[key] = [shot(c, key) for c in credits]
        print("Recorded", key, flush=True)
    patches = {}
    for before, after in TRANSFERS:
        pos = next(j for j in range(63) if slots[j] == before)
        patches[f"{before}-{after}"] = {
            "credit": pos + 1,
            "trial": shot(pos + 1, change=after),
        }
    starts = {}
    for h in sorted(touched):
        counts = Counter(map(lambda w: int(w) & 7, base.words(h)))
        starts[str(h)] = [counts[i] for i in range(6)]
    return dict(starts=starts, trials=trials, transfers=patches)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if args.record:
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(
        "Verified 257 chooser messages, source settlements and same-bank exterior surveys."
    )
