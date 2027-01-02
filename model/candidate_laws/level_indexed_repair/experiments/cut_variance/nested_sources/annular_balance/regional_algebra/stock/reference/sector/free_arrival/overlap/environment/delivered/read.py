"""Read observer 55's delivered answer on observer 2's receipt clock."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ENV = HERE.parent
BASE = run_path(str(ENV / "read.py"))
R = BASE["R"]
load = BASE["load"]
SOURCE = load(R["FRESH"] / "books.json.gz")["1522"]["arms"]
PANEL = load(ENV / "all.json.gz")["1522"]
GEO = load(R["CUT"] / "books-202-1500.json.gz")
SITES = {int(k): v for k, v in GEO["sites"].items()}
PATH = (55, 32, 32)


def payer(h, book):
    return next(
        (SITES[h]["priority"][(int(w) & 7) - 3] for w in book if int(w) & 7 >= 3), None
    )


def answer(book):
    return payer(55, book) == 74


def cleared(words):
    return {h: bytes(w & 231 for w in bytes.fromhex(v)).hex() for h, v in words.items()}


def read2(tape, swap=False):
    count = 0
    for i, w in enumerate(tape):
        if w & 7 < 3:
            continue
        count += 1
        mark = (w >> 3) & 3
        if mark:
            assert mark in (1, 2)
            return (mark == (1 if swap else 2)), payer(2, tape[: i + 1]), count
    return None


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = load(HERE / "reports.json.gz")
    assert set(data) == set(R["KEYS"])
    sink = GEO["sink"]
    prior = load(ENV.parent / "prior-1522.json.gz")
    initial = {int(h): int(x, 16) & 231 for h, x in prior.items()}
    contacts = {
        h: [
            (v, None if v == sink else 3 + SITES[v]["priority"].index(h))
            for v in cfg["near"]
        ]
        for h, cfg in SITES.items()
    }
    tick = Counter()
    yes = Counter()
    launch = Counter()
    prestage = Counter()
    summary = {}
    unmarked = {}
    for key, arms in data.items():
        assert set(arms) == set(PANEL[key]) and len(arms) == 40
        for home, cases in arms.items():
            original = tuple(map(cleared, [SOURCE[key]["source"], PANEL[key][home]]))
            last = initial.copy()
            for raw in original:
                for station, v in raw.items():
                    h = int(station)
                    for w in bytes.fromhex(v):
                        if w & 7 < 3:
                            assert w & 7 == ((last[h] & 7) + 1) % 3
                            last[h] = w
                        else:
                            last[h] |= w & 248

            def prefix(h):
                return b"".join(
                    bytes.fromhex(words.get(str(h), "")) for words in original
                )

            flag = answer(prefix(55))
            prestage[payer(2, prefix(2))] += 1
            assert not any((v >> 3) & 3 for v in last.values())
            control = key in ("2/0", "3/0") and int(home) in (105, 113)
            assert set(cases) == ({"send", "silent", "swap"} if control else {"send"})
            for mode, steps in cases.items():
                mask = (
                    0
                    if mode == "silent"
                    else ((2, 1) if mode == "swap" else (1, 2))[flag]
                )
                saved = last.copy()
                saved[55] |= mask << 3
                tape = prefix(2)
                closure = None
                for n, (u, raw) in enumerate(zip(PATH, steps, strict=True), 1):
                    expected = BASE["release"](u, saved, contacts, sink)
                    assert {str(h): w.hex() for h, w in expected.items()} == raw
                    for h, book in expected.items():
                        assert book[-1] & 7 < 3
                        saved[h] = book[-1]
                    tape += expected.get(2, b"")
                    if closure is None and read2(tape) is not None:
                        closure = n
                x = read2(tape, mode == "swap")
                if mode == "silent":
                    assert x is None
                    continue
                decoded, first, n = x
                assert decoded == flag
                if flag:
                    assert first == payer(2, prefix(2)) and first in (1, 9)
                if mode == "send":
                    launch[closure] += 1
                    tick[n] += 1
                    unmarked[key, home] = bytes(w & 231 for w in tape)
                    if decoded:
                        assert n > 1
                        yes[first] += 1
                    if control:
                        summary[key, home] = (decoded, first, n, closure)
            if control:
                assert all(
                    list(map(cleared, step)) == list(map(cleared, cases["send"]))
                    for step in cases.values()
                )
    print("Delivery", launch, "YES", yes, "ticks", min(tick), max(tick), flush=True)
    print("controls", summary)
    assert all(unmarked[key, "105"] == unmarked[key, "113"] for key in ("2/0", "3/0"))
    assert summary == {
        ("2/0", "105"): (True, 1, 2, 2),
        ("2/0", "113"): (False, 1, 2, 2),
        ("3/0", "105"): (True, 9, 3, 1),
        ("3/0", "113"): (False, 9, 3, 1),
    }
    assert yes == {1: 5, 9: 5}
    assert prestage == {1: 96, 9: 448, None: 96}
    assert launch == {1: 298, 2: 226, 3: 116}
    assert sum(tick.values()) == 640 and min(tick) == 1 and max(tick) == 7


if __name__ == "__main__":
    check()
