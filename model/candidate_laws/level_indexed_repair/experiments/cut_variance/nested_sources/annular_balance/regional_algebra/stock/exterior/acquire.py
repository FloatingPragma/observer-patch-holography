"""Send two source facts to one exterior observer using ordinary funded turns."""
from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ANN = HERE.parents[2]
CUT = ANN.parents[1]
BUDGETS = {1: 3, 2: 6, 4: 4, 6: 6, 13: 6}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def paid_prefix(word):
    delta = 0
    for w in bytes.fromhex(word):
        delta += 1 if (w & 7) < 3 else -1
        if delta > 0:
            return True
    return False


def mount(law, pay, sites, source, old, mode):
    s = law["reserve"](source, BUDGETS)
    law["advance_reserved"](s, BUDGETS, limit=0)
    start = len(source.words(1))

    def issue(h, count):
        pay(s, array("i", [h] * count))

    def prime(h, final_peer):
        for _ in range(3):
            issue(h, 1)
            slot = int(s.words(h)[-1]) & 7
            if sites[h]["near"][slot] == final_peer:
                return
        raise AssertionError("A full turn missed the enrolled peer")

    def selected(h):
        if mode == "off":
            return False
        if mode == "on":
            return True
        return paid_prefix(old.get(str(h), ""))

    prime(6, 19)
    prime(4, 1)
    issue(13, 3)
    issue(2, 3)
    if selected(6):
        issue(6, 3 if mode == "leak" else 1)
    issue(2, 3)
    # Relay 1 only reads its own fresh entries between the two receipts from 2.
    slots = sites[1]["priority"]
    window = [int(w) & 7 for w in s.words(1)[start:]]
    first, last = (i for i, v in enumerate(window) if v == 3 + slots.index(2))
    if 3 + slots.index(6) in window[first + 1:last]:
        issue(1, 3)
    if selected(4):
        issue(4, 1)
    issue(13, 3)
    return law["paid_words"](source, s)


def acquire():
    law = run_path(str(CUT / "acquire.py"))
    pay = run_path(str(CUT / "source_telemetry/held_work/measure.py"))["pay"]
    geo = load(CUT / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    originals = load(ANN / "books.json.gz") | load(HERE.parent / "books.json.gz")
    result = {}
    for seed in (1500, 1502, 1507, 1508):
        base = law["Settlement"](law["prepare"](202, seed=seed, stock=4, reverse_priority=True)).advance()
        for mask in range(8):
            optional = [h for j, h in enumerate((9, 4, 6)) if mask & (1 << j)]
            for donor in (0, 3):
                key = f"{mask}/{donor}"
                source = law["settle"](base, [donor, *optional])
                old = law["paid_words"](base, source)
                assert old == originals[str(seed)]["arms"][key]
                assert (source.stock[source.a.active] == 1).all()
                result[f"{seed}/{key}"] = {
                    "credit4": int(source.credit[4]),
                    "books": {mode: mount(law, pay, sites, source, old, mode)
                              for mode in ("report", "off", "on", "leak")},
                }
        print("Replayed", seed, flush=True)
    return result


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    data = acquire()
    path = HERE / "books.json.gz"
    if args.record:
        raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert data == load(path)
    print("Verified 256 controlled native queries at the four counted openings.")
