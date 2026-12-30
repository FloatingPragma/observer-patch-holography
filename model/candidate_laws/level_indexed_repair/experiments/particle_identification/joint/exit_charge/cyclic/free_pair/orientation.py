"""Check orientation ambiguity and a matched-copy correction on archived deliveries."""

import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "shared.py"))
R = S["READER"]
F, H = R["FIVE"], R["EIGHT"]
EVEN = (0, 2, 4)
CLASHES = (
    ("447", "044", "445", "040", "101001000010000011"),
    ("402", "000", "472", "020", "101001001010000001"),
    ("415", "044", "401", "004", "101001001010001010"),
)


def rotate(h, k):
    return h[k:] + h[:k]


def charts(t, shifts):
    return tuple(rotate(h, int(k)) for h, k in zip(t, shifts, strict=True))


def labelled(code):
    return F[int(code[0])], H[int(code[1])], H[int(code[2])]


def catalogues(data, level):
    r = {int(u): row for u, row in data["roster"].items()}
    sites = sorted(r)
    count = 1 if level == 3 else 2
    labs = [R["fan"]["mount"](r.get, *a) for a in R["ANCHORS"][level][:count]]
    for cols in data["cases"]["survey-1" if level == 3 else "survey0"]:
        rows = list(R["unpack"](cols, len(R["ROWS"])))
        for side in range(2):
            slots = [[sites.index(u) for u in lab[2][side]] for lab in labs]
            out = {}
            for h, row in zip(R["ROWS"], rows, strict=True):
                out[h] = tuple(R["read_panel"]([[x >= 3 for x in row[i][:2]] for i in arm])
                               for arm in slots)
            yield out


def check():
    triples, _, z = S["labels"]()
    data = json.loads(gzip.decompress((HERE / "fan.json.gz").read_bytes()))
    calibration, *controls = catalogues(data["3"], 3)
    assert all(c == calibration for c in controls)
    single = {h: v[0] for h, v in calibration.items()}

    # Three equalities and three sign changes form an odd cycle.
    for j, (left, a, right, b, expected) in enumerate(CLASHES):
        assert triples[z[triples.index(labelled(right))]] == labelled(CLASHES[(j+1) % 3][0])
        for name, shifts in ((left, a), (right, b)):
            assert all(int(x) in EVEN for x in shifts)
            assert "".join(single[h] for h in charts(labelled(name), shifts)) == expected

    # In the enlarged problem even the application settings can coincide.
    assert triples[z[triples.index(labelled("001"))]] == labelled("047")
    assert charts(labelled("047"), (3, 3, 3)) == labelled("001")

    selected = {rotate(h, k) for h in F + H for k in EVEN}
    assert len(selected) == 34
    lookup = {(single[h], single[rotate(h, 1)]): h for h in selected}
    assert len(lookup) == len(selected)
    # A physical row needs its ring type to identify its enrolled label.
    inverse = []
    for alphabet in (F, H, H):
        codes = {}
        for h, k in product(alphabet, EVEN):
            assert codes.setdefault(rotate(h, k), h) == h
        inverse.append(codes)

    for level in (4, 5, 202):
        for observed in catalogues(data[str(level)], level):
            assert {lookup[observed[h]] for h in selected} == selected
            assert all(lookup[observed[h]] == h for h in selected)
            # Table composition across three preparations, not a simultaneous
            # six-source run. No rotation or donor label enters lookup.
            for t, shifts in product(triples, product(EVEN, repeat=3)):
                result = tuple(decoder[lookup[observed[h]]] for decoder, h in
                               zip(inverse, charts(t, shifts), strict=True))
                assert result == t
    print("Three report ties exclude a single sign. Two copies distinguish the 34 settings.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
