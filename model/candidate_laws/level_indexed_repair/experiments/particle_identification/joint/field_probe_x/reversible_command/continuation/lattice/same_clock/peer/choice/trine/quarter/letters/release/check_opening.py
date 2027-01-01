"""Verify one uninterrupted release and the two-question calibration bound."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "check.py"))
R = C["R"]
HASHES = {
    4: "1ab452e6488644c4e7fd971efcbd40bb7cb1a875bdfe5bfb4797e22875247ca6",
    5: "ac139e3d0bf517729e146c0be34ec88181ef8c4b088ca2e22e44378c01a3e93c",
    6: "c57f1270637c08991789762067b9339de35a6fe9826f4f9d6aa2df8a48655fea",
}


def reading(word, page, mark, authors):
    # Use R's final retained page, including the possibility of a later
    # author. The original page at credit two is audited separately.
    seen = page and page[0] in authors
    return C["observe"](word, seen, mark, len(mark))


def exterior(words, pages, front, private):
    return (
        tuple(sorted((u, w) for u, w in words.items() if u not in private and w)),
        tuple(
            sorted(
                (e, tuple(sorted(page.items())))
                for e, page in pages.items()
                if page and e[0] not in private
            )
        ),
        tuple(front),
    )


def trine(data):
    # Equal priors, no ticket label. Score the two settings separately.
    laws = []
    same = split_errors = correlation = total = 0
    for axis in (0, 4):
        zpool = []
        for s in (1, -1):
            keys = [f"{v}{x}0" for v, x in R["Q"]["enroll"](axis, s < 0)]
            assert len(keys) == 32
            joint = Counter(data[k][0] for k in keys)
            opposed = (s, -s) if axis == 0 else (-s, s)
            assert joint == {(s, s): 8, opposed: 24}
            assert Counter(data[k][1] for k in keys) == {s: 8, -s: 24}
            for k in keys:
                (z, m), n = data[k][:2]
                same += z == m
                split_errors += int(z != m and (z if axis == 0 else m) != s)
                correlation -= s * n
                total += 1
            zpool.extend(keys)
        laws.append([Counter(data[k][i] for k in zpool) for i in (2, 3)])
    assert laws[0] == laws[1]
    # REFIT at zero error. The N correlation 1/2 would have to be <=
    # the same-answer fraction 1/4 since the split error count is zero.
    assert (total, same, split_errors, correlation) == (128, 32, 0, 64)
    assert correlation > same


def audit(archive, lab, old):
    width = archive["mount"][0]
    station, dose, date = (1096, 51, 3) if width == 4 else (32674312, 33, 14)
    assert lab["mount"] == archive["mount"] and lab["station"] == station
    chart = {int(u): v for u, v in lab["chart"].items()}
    assert all(chart[int(k)] == v for k, v in archive["chart"].items())
    cells = archive["cells"]
    j = archive["root"]
    e, r = lab["source"], lab["receiver"]
    assert (e, r) == (cells[2]["e0"], chart[j][0][0])
    authors = {r, j, chart[j][0][1]}
    start = {c[k]: m for c in cells for k, (_, m, _) in R["D"]["template"]().items()}
    data, straight, fronts, blind, registration = {}, {}, {}, {}, {}
    volumes = {}
    joint_classes, n_classes = {}, {}
    many = 0
    assert set(lab["rows"]) == {tag for tag, _, _ in R["Q"]["programs"]()}
    for tag, _, turn in R["Q"]["programs"]():
        reference = archive["records"][tag + "0"]
        forecast = old[tuple(map(int, tag))]
        assert set(lab["rows"][tag]) == {str(dose), str(dose - 1)}
        for n in (dose - 1, dose):
            out = lab["rows"][tag][str(n)]
            words = {int(u): bytes.fromhex(w) for u, w in out["words"].items()}
            src, pages = C["match"](words, chart, start)
            assert words[j].hex().startswith(reference[str(j)])
            assert words[r].hex().startswith(reference[str(r)])
            assert R["observe"](words[j][:4]) == forecast[0]
            counts = {u: Counter(x % 8 for x in word) for u, word in words.items()}
            assert counts == volumes.setdefault(n, counts)
            marks = C["marks"](words, e, r, src)
            assert marks == out["front"] and len(marks) == date - (n < dose)
            assert not any(marks[: date - 1])
            final = pages[r, len(words[r]) - 1].get(3)
            early = pages[r, C["indices"](words[r])[1]].get(3)
            assert out["page"] == (list(final) if final else None)
            assert bool(early) == bool(final and final[0] in authors)
            if n < dose:
                assert C["observe"](words[r], early, marks, date) is None
                continue
            many += int(bool(final) and not early)
            # Removing just the reporter's counts leaves every exposed
            # payment and page independent of the split at fixed U signs.
            view = exterior(words, pages, (), start)
            assert blind.setdefault(tag[1], view) == view
            if turn:
                assert marks[-1] == 0
                continue
            m = reading(words[r], final, marks, authors)
            assert m == C["observe"](words[r], early, marks, date) == forecast[4]
            straight[tag] = m
            fronts[tag] = marks
            exposed = exterior(words, pages, marks, start)
            registration[tag] = exposed
            triple = tuple(C["sign"](words[j][i]) for i in C["indices"](words[j])[:3])
            assert joint_classes.setdefault((triple, m), exposed) == exposed
        # Second permitted setting. Ordinary direct N, same registration
        # evaluated on its matched contacts by passive propagation.
        alt = {
            int(u): bytes.fromhex(w)
            for u, w in archive["records"][tag + "7"].items()
            if w
        }
        src, pages = C["match"](alt, chart, start)
        marks = C["marks"](alt, e, r, src)
        assert marks == [0, 0]
        assert R["observe"](alt[j][:4]) == forecast[7]
        if not turn:
            data[tag] = (
                (forecast[0], straight[tag]),
                forecast[7],
                registration[tag],
                exterior(alt, pages, marks, start),
            )
            triple = tuple(C["sign"](alt[j][i]) for i in C["indices"](alt[j])[:3])
            assert n_classes.setdefault(triple, data[tag][-1]) == data[tag][-1]
    assert len(blind) == 8 and many == 16
    assert len(set(registration.values())) == 16
    assert len({y[3] for y in data.values()}) == 8
    trine(data)
    C["phase"](fronts, date, old, straight)
    for t, v in product(range(8), repeat=2):
        a = f"{v}{t}0"
        b = f"{R['Q']['rotate'](v)}{t}0"
        assert registration[a][:2] == registration[b][:2]
    print(width, date, many, "64 M readings. Equal exterior pools on both choices.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    old = R["check"]()
    original = json.loads(decompress((C["QDIR"] / "books.json.gz").read_bytes()))
    for lab in original:
        width = lab["mount"][0]
        raw = decompress((HERE / f"opening{width}.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == HASHES[width]
        audit(lab, json.loads(raw), old)
