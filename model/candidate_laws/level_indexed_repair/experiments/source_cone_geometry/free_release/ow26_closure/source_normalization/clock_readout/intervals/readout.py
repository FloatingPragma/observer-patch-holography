"""What can W read from a single registration, without grant labels?"""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "peer.py"))
W, ABC, load = LAB["W"], LAB["ABC"], LAB["load"]


def archive():
    # Keep the entire prediction, including the unmounted donor.
    predicted = LAB["forecast"]()
    encoded = LAB["encode"](predicted)
    assert sha256(encoded).hexdigest() == (
        "9dccf6acec51f6b60442853ae79493eae0aec5c2f534134381b9fb2bc9c64b77")
    assert W % 2 == 0 and all(u % 2 for u in ABC)
    del predicted["2"]
    raw = decompress((HERE / "paired.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "3d356a59cfa637509a78895c665cdb626f237f9fd25123c0c5d6d6b765fea526")
    assert raw == LAB["encode"](predicted)
    previous = load(HERE.parent / "reports.json.gz")
    total = 0
    for u, cases in predicted.items():
        for key, (front, back) in cases.items():
            assert len(front) == 95
            for full, prefix in zip((front, back), previous[u][key], strict=True):
                assert full[:len(prefix)] == prefix
                assert sorted(full) == full
                total += len(full)
    assert total == 5377
    return predicted


def distance(series, target, n, relative):
    """Minimum unequal positions across targets after an optional origin shift."""
    def different(a, b):
        counts = Counter(x-y for x, y in zip(a[:n], b[:n], strict=True))
        return n - (max(counts.values()) if relative else counts[0])

    return min(different(series[i], series[j]) for i, j in combinations(series, 2)
               if target[i] != target[j])


def decoder(series, target, indices, relative):
    table = {}
    for key, values in series.items():
        origin = values[indices[0]-1] if relative else 0
        word = tuple(values[j-1] - origin for j in indices)
        if table.setdefault(word, target[key]) != target[key]:
            return None
    return table


def signed_control(cases, profiles, work, c, slots, roster):
    """Hide all cuts between grants. Retain the supplied start of the series."""
    books = {k: b"".join(bytes.fromhex(s["books"].get(str(W), ""))
                         for s in case["shots"]) for k, case in cases.items()}
    signs = {k: bytes(v >= 3 for v in book) for k, book in books.items()}
    assert all(len(seq) == 264 and sum(seq) == 95 for seq in signs.values())
    for target, n in ((work, 92), (profiles, 163)):
        assert distance(signs, target, n-1, False) == 0
        assert distance(signs, target, n, False) > 0
    direct, donor = "1", "donor 1 plus "
    assert profiles[direct][0] == profiles[donor][0] == {ABC[1]}
    assert work[direct] == work[donor] == 5
    assert books[direct][:115] == books[donor][:115]
    assert c[direct][:31] == c[donor][:31]
    for key, credit, entry, position, payer in (
        (direct, 8, 5, 116, "788151"), (donor, 10, 2, 117, "788105")
    ):
        stops = [i for i, inc in enumerate(signs[key], 1) if inc]
        assert stops[31] == 96 and stops[38] == position
        assert c[key][30:32] == [7, credit]
        assert books[key][115] == entry
        sender = roster[str(W)]["incoming"][slots[key][38]-3]
        assert str(sender).endswith(payer)
    assert books["paid"] == books["012"]


def check():
    data = LAB["extended"]()
    reports = archive()
    cases = data["cases"]
    panel = load(HERE.parent.parent / "books.json.gz")
    menu = LAB["OLD"]["R"]["build"]()
    meter = LAB["OLD"]["R"]["amounts"]
    work, profiles = {}, {}
    for key, case in cases.items():
        sample = panel["cases"][key]
        filled, phase, *_ = menu[meter(case["readings"], data["roster"])]
        profiles[key] = (frozenset(filled), phase)
        work[key] = LAB["OLD"]["R"]["price"](sample["adaptive"], panel["roster"])
        assert work[key] == 6 - len(filled)
    names = {k: k for k in cases}
    assert len(set(profiles.values())) == 14 and profiles["012"] == profiles["paid"]
    slots = {k: [v for shot in case["shots"]
                 for v in bytes.fromhex(shot["books"].get(str(W), "")) if v >= 3]
             for k, case in cases.items()}
    assert all(len(seq) == 95 for seq in slots.values())
    assert slots["012"] == slots["paid"]
    for target, n in ((work, 49), (profiles, 57)):
        assert distance(slots, target, n-1, False) == 0
        assert distance(slots, target, n, False) == 1

    for u, first, gap in zip(ABC, (35, 78, 32), (16, 12, 25), strict=True):
        series = {k: reports[str(u)][k][0] for k in cases}
        assert distance(series, names, first-1, False) == 0
        assert distance(series, names, first, False) > 0
        assert distance(series, names, 95, False) == gap
        assert series["paid"] == [x + 1 for x in series["012"]]

    # C's reports alone. No issue, incoming slot, grant label or source
    # name enters a word. An unknown origin shifts every reading equally.
    c = {k: reports[str(ABC[2])][k][0] for k in cases}
    for target, n, gap in ((work, 31, 34), (profiles, 32, 25)):
        assert distance(c, target, n-1, True) == 0
        assert distance(c, target, n, True) == 1
        assert distance(c, target, 95, True) == gap
    for target, relative, marks, size in (
        (work, True, (1, 17, 31), 9),
        (profiles, True, (32, 49, 66), 14),
        (names, False, (40, 49, 52), 15),
    ):
        assert len(decoder(c, target, marks, relative)) == size
        assert all(decoder(c, target, pair, relative) is None
                   for pair in combinations(range(1, 96), 2))

    # Test the continuation from the profile read by 32 on the known menu.
    # In particular, a tied profile must not require the preparation label.
    labels = decoder(c, profiles, tuple(range(1, 33)), True)
    future = {}
    for key, seq in c.items():
        profile = labels[tuple(x-seq[0] for x in seq[:32])]
        continuation = (slots[key][32:], [x-seq[31] for x in seq[32:]])
        assert future.setdefault(profile, continuation) == continuation
    assert len(future) == 14
    signed_control(cases, profiles, work, c, slots, data["roster"])
    b = reports[str(ABC[1])]
    assert [b["0"][0][j-1] for j in (77, 78, 86, 87)] == [23, 23, 24, 26]
    assert [b["1"][0][j-1] for j in (77, 78, 86, 87)] == [22, 25, 26, 28]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    print("All 5,377 reports agree, including the original prefixes.")
