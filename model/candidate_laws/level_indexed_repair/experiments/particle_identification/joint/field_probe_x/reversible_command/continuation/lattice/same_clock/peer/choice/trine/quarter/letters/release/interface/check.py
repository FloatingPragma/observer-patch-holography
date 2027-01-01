"""Rebuild every paid path, then give the detector only exterior receipts."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPENING = run_path(str(HERE.parent / "check_opening.py"))
C, R = OPENING["C"], OPENING["R"]
Q = R["Q"]
CASES = {
    "choices4": (
        56,
        3,
        "8c4d7040138332fc758d24f633a1cc580b1be9708ab0d3e1d4e408fac9c8e0fe",
    ),
    "full4": (
        64,
        5,
        "07d926c5fb92267c21e0bf75a0bcb33067ba3635cf672813f90902d6571cd2f0",
    ),
    "choices5": (
        33,
        14,
        "10ed129a01507c38d20f14812a54713904ff8f4871592f05b982ae4d48ec4fa0",
    ),
    "choices6": (
        33,
        14,
        "fdb6767da27d11523bd37fa0c295186f0e38852807b8687eaad17a876eddc965",
    ),
}


def detect(outlets, receiver, date):
    # No access to the writing orders, the private books or any global date.
    signs = []
    for word in outlets:
        assert 3 <= word[0] % 8 <= 5
        signs.append(C["sign"](word[0]))
    assert len(receiver) >= date and receiver[date - 1] in (0, 1)
    return (*signs, 1 - 2 * receiver[date - 1])


def payees(cells, q):
    return [(c["uv"[i]], c["xy"[i]]) for c, i in zip(cells, Q["bits"](q), strict=True)]


def audit(name, original, direct):
    dose, date, digest = CASES[name]
    raw = decompress((HERE / f"{name}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == digest
    lab = json.loads(raw)
    width = original["mount"][0]
    assert lab["mount"] == original["mount"] and lab["dose"] == dose
    assert lab["station"] == (1096 if width == 4 else 32674312)
    chart = {int(u): c for u, c in lab["chart"].items()}
    assert all(chart[int(u)] == c for u, c in original["chart"].items())
    cells, j = original["cells"], original["root"]
    e, r = lab["source"], lab["receiver"]
    assert (e, r) == (cells[2]["e0"], chart[j][0][0])
    start = {c[k]: m for c in cells for k, (_, m, _) in R["D"]["template"]().items()}
    assert len(start) == 39 and r not in start and r not in chart[e][0]
    for c in cells:
        assert c["u"] % 2 == 0 and c["v"] % 2 == 1
        assert c["v"] in chart[c["u"]][0] and c["u"] in chart[c["v"]][0]
    classes = [{} for _ in range(4)]
    seen, exposures, numbers = {}, {}, {}
    assert len(lab["rows"]) == 256
    for v, t, q in product(range(8), range(8), range(4)):
        key = f"{v}{t}0{q}"
        row = lab["rows"][key]
        words = {int(u): bytes.fromhex(w) for u, w in row["words"].items()}
        src, pages = C["match"](words, chart, start)
        marks = C["marks"](words, e, r, src)
        assert marks == row["front"] and len(marks) == date and not any(marks[:-1])
        # Verify the original preparation at each private site from a
        # direct book, including all 33 issues and their paired receipts.
        before = original["records"][key]
        for c in cells:
            for k in R["D"]["template"]():
                h = c[k]
                n = 1 if k in ("u", "v") else len(bytes.fromhex(before[str(h)]))
                assert words[h][:n] == bytes.fromhex(before[str(h)])[:n]
        routes = payees(cells, q)
        for source, u in routes:
            assert u not in start and src[u, 0][0] == source
        got = detect([words[u] for _, u in routes], marks, date)
        x, y, u, w = got
        expected = direct[v, t, 0]
        assert x * y * u == expected[q]
        short = name == "choices4" and q < 2
        assert x * y * w == (x * y if short else expected[q + 4])
        assert not short or w == 1
        public = OPENING["exterior"](words, pages, marks, start)
        assert classes[q].setdefault(got, public) == public
        seen[v, t, q] = got
        exposures[v, t, q] = numbers.setdefault(public, len(numbers))
    counts = [len(set(group.values())) for group in classes]
    assert counts == ([8, 8, 16, 16] if name == "choices4" else [16] * 4)
    print(name, "full exterior histories per choice", counts)
    if name != "choices4":
        quotient(seen, exposures)
    return seen


def quotient(seen, exposures):
    # Compare the catalogue of joint laws with the entire vector space
    # of one-copy functions. The Walsh characters below are orthogonal.
    signs = {}
    for v, t in product(range(8), repeat=2):
        z = seen[v, t, 0]
        x = z[0], seen[v, t, 1][0]
        y = z[1], seen[v, t, 2][1]
        u, w = z[2:]
        for q in range(4):
            assert seen[v, t, q] == (x[q & 1], y[q >> 1], u, w)
        assert tuple(1 - 2 * b for b in Q["bits"](t)) == (x[0], y[0], u)
        assert tuple(1 - 2 * b for b in Q["bits"](t ^ v)) == (x[1], y[1], w)
        signs[x + y + (u, w)] = v, t
    assert len(signs) == 64
    basis = [m for m in range(64) if m & 3 != 3 and m & 12 != 12]
    assert len(basis) == 36
    for m in range(1, 64):
        cuts = {1: [], -1: []}
        for bits, key in signs.items():
            parity = (-1) ** sum(x < 0 and (m >> i) & 1 for i, x in enumerate(bits))
            cuts[parity].append(key)
        assert len(cuts[1]) == len(cuts[-1]) == 32
        equal = all(
            Counter(exposures[k + (q,)] for k in cuts[1])
            == Counter(exposures[k + (q,)] for k in cuts[-1])
            for q in range(4)
        )
        assert equal == (m not in basis)

    # Verify equalities for the six original poles, including all records.
    for q in range(4):
        groups = {}
        for axis, neg in product((0, 4, 7), range(2)):
            keys = list(Q["enroll"](axis, neg))
            groups[axis, neg] = Counter(exposures[k + (q,)] for k in keys)
            assert len(keys) == 32
            signs_q = Counter()
            for k in keys:
                x, y, u, w = seen[k + (q,)]
                signs_q[x * y * u, u * w] += 1
            assert sum(n for (a, c), n in signs_q.items() if c == -1) == (
                16 if axis == 7 else 24
            )
            if q == 0 and axis != 7:
                assert all(
                    (a if axis == 0 else a * c) == 1 - 2 * neg for a, c in signs_q
                )
            if q == 3 and axis == 7:
                assert all(a * c == 1 - 2 * neg for a, c in signs_q)
        assert groups[0, 0] + groups[0, 1] == groups[4, 0] + groups[4, 1]
        assert (
            groups[0, 0] + groups[4, 0] + groups[7, 0]
            == groups[0, 1] + groups[4, 1] + groups[7, 1]
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = decompress((C["QDIR"] / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    labs = json.loads(raw)
    direct = {}
    for lab in labs:
        for v, t in product(range(8), repeat=2):
            answers = tuple(
                R["observe"](
                    bytes.fromhex(lab["records"][f"{v}{t}0{q}"][str(lab["root"])])[:4]
                )
                for q in range(8)
            )
            assert direct.setdefault((v, t, 0), answers) == answers
    control, *runs = [audit(s, labs[int(s[-1]) - 4], direct) for s in CASES]
    assert runs[0] == runs[1] == runs[2]
    assert sum(a != runs[0][k] for k, a in control.items()) == 64
    print("768 four-sign answers, 28 invisible contrasts, two six-pole identities.")
