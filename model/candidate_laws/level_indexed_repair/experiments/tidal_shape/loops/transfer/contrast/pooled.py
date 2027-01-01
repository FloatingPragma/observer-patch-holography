"""What the pulse and the moved unit can contribute under pooled prices."""

from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
HAND = run_path(str(HERE / "handling.py"))
LAB, CUT = HAND["LAB"], HAND["CUT"]
add, reduce = HAND["add"], HAND["reduce"]
SHIFT = {(83, -2): 1, (110, 83): -1, (85, 114): -1, (151, 114): 1, (188, 147): 1}


def insert(panel, simple, wide, control):
    words, row = panel
    start = {int(u): t for u, t in row["start"].items()}
    pred, succ, edges = LAB["links"](words, start, row["sink"])
    CUT["forest"](edges, simple)
    path, root, basis = HAND["forest"](words, edges)
    for f in basis.values():
        reduce(f, wide, True)
    if control:
        def value(f):
            return sum(n*((10000 if k[1] >= 0 else 0)+SHIFT.get(k, 0)) for k, n in f.items())

        offset = {x: value(f) for x, f in path.items()}
        for x, y in edges:
            price = {(x[0], y[0]): 1, (x[0], -HAND["width"](words, x)): 1}
            assert root[x] == root[y] and offset[y]-offset[x] == value(price) > 0
        ordered = run_path(str(HERE / "fourth.py"))["ordered"]
        ordered(pred, succ, offset, root)
    return {(x[0], y[0]) for x, y in edges}


def main():
    simple, wide, contacts = {}, {}, set()
    for panel in LAB["H"]["panels"]():
        contacts.update(insert(panel, simple, wide, True))
    assert len(contacts) == 422 and (len(simple), len(wide)) == (210, 336)
    pairs = [(u, v) for u, v in contacts if u < v and (v, u) in contacts]
    assert len(pairs) == 208

    def fixed(table):
        return sum(not reduce(add({(u, v): 1, (v, u): 1}, CUT["ROUND"], -1), table)
                   for u, v in pairs)

    assert fixed(simple) == 152
    key = LAB["SOURCE"]["A"]
    row = json.loads(decompress((LAB["LOOPS"] / "source.json.gz").read_bytes()))[key]
    cases = json.loads(decompress((HERE / "books.json.gz").read_bytes()))[0][key]
    for label in ("221", "to0"):
        words, start = LAB["decode"](row, cases[label], label, 0)
        s, w = simple.copy(), wide.copy()
        insert((words, row | {"start": start}), s, w, label == "221")
        assert len(s) == 211 and fixed(s) == 153 and not reduce(LAB["DELTA"], s)
        if label == "221":
            assert len(w) == 337 and reduce(LAB["DELTA"], w)
            assert not reduce(add(LAB["DELTA"], {(83, -2): 1}), w)
        else:
            assert len(w) == 339 and not reduce(LAB["DELTA"], w)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
    print("153 of 208 rounds fixed. Only the moved unit survives pooled handling.")
