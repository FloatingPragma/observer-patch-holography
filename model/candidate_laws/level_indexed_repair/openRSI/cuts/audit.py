"""Audit the expanded examples with integer flows and a separate prime."""

import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
LETTERS = "ABCDEFGO"


def mask(word):
    assert word and set(word) <= set(LETTERS[:-1]) and len(word) == len(set(word))
    return sum(1 << LETTERS.index(c) for c in word)


def rank(rows):
    p = 65537
    a = np.array(rows, dtype=np.int64) % p
    assert a.shape == (126, 127)
    r = 0
    for j in range(127):
        nonzero = np.flatnonzero(a[r:, j])
        if not len(nonzero):
            continue
        i = r + nonzero[0]
        a[[i, r]] = a[[r, i]]
        a[r] = a[r] * pow(int(a[r, j]), -1, p) % p
        a[r + 1 :] = (a[r + 1 :] - a[r + 1 :, j, None] * a[r]) % p
        r += 1
    return r


def verify_export(path):
    specs = json.loads((path / "facets.json").read_bytes())["facets"]
    assert len(specs) == 17
    unique = {}
    certificates = []
    for item in specs:
        left, right = item["lhs"], item["rhs"]
        assert all(w == 1 for term, w in left + right)
        width = (len(right) + 7) // 8
        raw = (path / item["map_file"]).read_bytes()
        assert len(raw) == width << len(left)
        values = [
            int.from_bytes(raw[k : k + width], "little")
            for k in range(0, len(raw), width)
        ]
        assert max(values) < 1 << len(right)
        for letter in LETTERS:
            a, b = [
                sum(1 << i for i, (t, _) in enumerate(side) if letter in t)
                for side in (left, right)
            ]
            assert values[a] == b
        for i, v in enumerate(values):
            for j in range(len(left)):
                assert (v ^ values[i ^ (1 << j)]).bit_count() <= 1
        coeff = [0] * 127
        for sign, terms in ((1, left), (-1, right)):
            for term, w in terms:
                coeff[mask(term) - 1] += sign * w
        assert any(coeff)
        graphs = json.loads((path / item["graphs_file"]).read_bytes())["graphs"]
        assert len(graphs) == 126
        keys = []
        for graph in graphs:
            labels = set(x for a, b, w in graph for x in (a, b))
            assert len(labels) == 35 and set(LETTERS) <= labels
            labels = list(LETTERS) + sorted(labels - set(LETTERS))
            edges = tuple((labels.index(a), labels.index(b), w) for a, b, w in graph)
            keys.append(unique.setdefault(edges, len(unique)))
        certificates.append((coeff, keys))
    assert len(unique) == 853
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / "cut"
        subprocess.run(
            ["c++", "-std=c++17", "-O2", str(HERE / "flow.cpp"), "-o", str(binary)],
            check=True,
        )
        data = "".join(
            str(len(edges)) + "\n" + "".join(f"{a} {b} {w}\n" for a, b, w in edges)
            for edges in unique
        )
        result = subprocess.run(
            [str(binary)], input=data, stdout=subprocess.PIPE, text=True, check=True
        )
    table = np.array(
        [list(map(int, line.split())) for line in result.stdout.splitlines()],
        dtype=np.int64,
    )
    assert table.shape == (len(unique), 127)
    for coeff, keys in certificates:
        assert not (table[keys] @ coeff).any() and rank(table[keys]) == 126
    print(
        len(certificates),
        "facets,",
        table.size,
        "equal flow and cut values, all ranks 126 modulo 65537.",
    )


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit(
            "Enable assertions. Pass a directory created by verify.py --export."
        )
    verify_export(Path(sys.argv[1]))
