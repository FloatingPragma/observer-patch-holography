"""Keep the ordinary neighbourhood and the marked endpoints in separate archives."""

import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))["LAB"]
F, R = 62737, 62742
WAITS = ("prompt", "pilot", "period", "third", "fourth")


def collect(bank, ix, roster, reverse, wait):
    from continuation import reserve, advance_reserved

    end = reserve(bank, {})
    advance_reserved(end, {}, reverse=bool(reverse))
    assert end.settled
    names = {i: u for u, i in ix.items() if end.a.active[i]}
    sites = {F, R}
    for _ in range(9):
        sites.update({names[v] for u in sites for v in end.near[ix[u]] if v in names})
    assert all(1 <= bank.a.stock[ix[u]] <= 4 for u in sites)
    books = {}
    for u in sites:
        i = ix[u]
        word = end.words(i).tobytes()
        books[u] = [[names.get(v) for v in end.near[i]],
                    [names.get(v) for v in end.priority[i]], word.hex()]
    return books


def get(radius, rev, gap, wait):
    design = ("three", gap, 1, radius, rev, "last", "three")
    t = LAB["native_trial"](design, wait, survey=collect, blind=True)
    return t["authored"], t["cuts"]


def check(marked, record):
    plain = HERE / "near.json.xz"
    source = json.loads(lzma.decompress(plain.read_bytes())) if marked else {}
    output = {}
    for radius in (64, 70):
        for rev in (0, 1):
            for gap in (2, 4, 6):
                key = f"{radius}/{rev}/{gap}"
                if not marked:
                    authored, books = get(radius, rev, gap, "plain")
                    assert not authored
                    paths = LAB["THREE"]["paths"](gap)
                    names = LAB["RIG"]["layout"](202, paths)[0]
                    output[key] = dict(books=books, launches=sorted({names[x] for p in paths for x in p}))
                    continue
                group = output[key] = {}
                reference = source[key]["books"]
                for wait in WAITS:
                    authored, books = get(radius, rev, gap, wait)
                    assert set(books) == set(map(int, reference))
                    for u, (near, order, word) in books.items():
                        original = reference[str(u)]
                        assert original[:2] == [near, order]
                        assert bytes(t % 8 for t in bytes.fromhex(word)).hex() == original[2]
                    keep = {u: books[u] for u in (F, R, 62741, 62725, 63206)}
                    group[wait] = dict(authored=authored, books=keep)
    file = HERE / "arrivals.json.xz" if marked else plain
    data = json.dumps(output, sort_keys=True, separators=(",", ":")).encode()
    if record:
        with file.open("xb") as dst:
            dst.write(lzma.compress(data))
    assert lzma.decompress(file.read_bytes()) == data
    print(len(output), "settled sets reproduced", file.name)


if __name__ == "__main__":
    args = sys.argv[1:]
    if not __debug__ or args not in ([], ["--marked"], ["--record"], ["--marked", "--record"]):
        raise SystemExit("Enable assertions. Use [--marked] [--record] to create a missing archive.")
    check("--marked" in args, "--record" in args)
