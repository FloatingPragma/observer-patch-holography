"""Replay two echoes on one clock at 33 and direct reversals at 18."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
F = R["F"]


def bill(path):
    # Each directed flight and each internal wait. Endpoints are
    # the actual issue and receipt, with no endpoint wait included.
    return Counter(zip(path, path[1:])) + Counter(zip(path, path[1:], path[2:]))


def costs(path, waits):
    return sum(count * waits.get(key, 1) for key, count in bill(path).items())


def echo(path, caller, k):
    hits = [i for i, u in enumerate(path) if u == caller]
    return path[hits[k - 1] : hits[k] + 1]


def check_pair(a, b, c, d):
    # a,b launch at 7. c,d launch at 33. In each pair the first
    # preparation pays 33, the second pays 52.
    x, y = echo(a, 7, 1), echo(b, 7, 1)
    assert (len(x), len(y)) == (7, 81)
    assert x[:3] == y[:3] == [7, 16, 33]
    assert x[-3:] == y[-3:] == [33, 16, 7]
    short, long = echo(c, 33, 1), echo(c, 33, 4)
    assert short == x[2:-2] == [33, 52, 33]
    assert long == y[2:-2] == echo(d, 33, 1)
    assert long[:2] == [33, 52] and long[-2:] == [52, 33]
    assert c[2:7] == d[76:81] == [33, 16, 33, 54, 33]
    assert c[:83] == short + [16, 33, 54] + long
    # Equality coefficient by coefficient, before choosing any times.
    assert bill(y) + bill(short) == bill(x) + bill(long)
    assert bill(y) + bill(c[:7]) == bill(x) + bill(d[:81])
    extra = bill(c[:83]) - (bill(short) + bill(long))
    assert bill(c[:83]) == bill(short) + bill(long) + extra
    assert sum(n for key, n in extra.items() if len(key) == 2) == 4
    assert sum(n for key, n in extra.items() if len(key) == 3) == 5

    # Observer 7's second return strictly encloses 9's first echo in A.
    ja, jb = (echo(p, 7, 2) for p in (a, b))
    ka, kb = (echo(p, 9, 1) for p in (a, b))
    assert len(ja) == 77 and ja[:2] == [7, 18] and ja[-2:] == [18, 7]
    assert jb == [7, 18, 7] and ka == [9, 18, 9]
    assert ja[44:47] == ka
    assert kb == [9, 18, 35, 52, 35, 56, 35, 18, 9]
    assert bill(jb) - bill(ja) == {(7, 18, 7): 1}
    assert bill(ka) - bill(kb) == {(9, 18, 9): 1}
    for path in (a, b):
        assert echo(path, 11, 1)[4:-4] == echo(path, 9, 1)
    assert bill(echo(a, 11, 1)) + bill(kb) == bill(echo(b, 11, 1)) + bill(ka)

    # Both assignments leave all signed words alone.
    examples = [(x, y), (c[:7], d[:81]), (short, long), (ja, jb), (ka, kb)]
    assert [[costs(p, {}) for p in pair] for pair in examples] == [
        [11, 159],
        [11, 159],
        [3, 151],
        [151, 3],
        [3, 15],
    ]
    waits = {(33, 52, 33): 149, (9, 18, 9): 13, (7, 18, 7): 161}
    assert [[costs(p, waits) for p in pair] for pair in examples] == [
        [159, 159],
        [159, 159],
        [151, 151],
        [163, 163],
        [15, 15],
    ]


def verify(data, routes):
    raw = decompress((HERE / "substitute.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "0e606f907a95ec9e771a48d6ef013f69643024972c0596ee0077bf477a0c507c"
    )
    records = json.loads(raw)
    prior = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    assert len(data) == 3 and records.keys() == data.keys() == prior.keys()
    for label, panel in records.items():
        roster = {int(k): row for k, row in prior[label]["roster"].items()}
        paths = []
        for donor in (33, 52):
            key = f"21-{donor}-1"
            old = data[label][key]
            assert panel[f"{donor}/7"]["words"] == old["words"]
            prep, signal, _ = panel[f"{donor}/33"]["words"]
            assert prep == old["words"][0]
            path, _ = F["R"]["route"](33, signal, roster, prior[label]["sink"])
            book = R["journal"](old, 33)
            through = old["cuts"]["33"] + len(bytes.fromhex(prep["33"]))
            assert R["tick"](book[through]) == 82 + (donor == 52)
            assert bytes.fromhex(signal["33"]) == bytes(
                map(int, "041325041" if donor == 33 else "0413250")
            )
            # A new arrival advances the clock once. No intervening tick
            # before its immediately following issue on either release.
            for words, emitter in ((signal, 33), (old["words"][1], 7)):
                for home, tape in words.items():
                    rest = bytes.fromhex(tape)[int(int(home) == emitter) :]
                    assert all((x >= 3) == (i % 2 == 0) for i, x in enumerate(rest))
            paths.append(path)
        a, b = (routes[label][f"21-{donor}-1"][1] for donor in (33, 52))
        check_pair(a, b, *paths)
        print(label, "both cores, clock comparisons and controls agree")


def check():
    R["main"](verify)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
