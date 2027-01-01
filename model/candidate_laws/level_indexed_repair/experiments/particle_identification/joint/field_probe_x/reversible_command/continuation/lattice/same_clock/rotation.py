"""Read two B streams, then open the neighbours' matched receipts for scoring."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "replay.py"))
N, LAB = R["N"], R["LAB"]
COUNTS = {"original": 41751, "forward": 41832, "reverse": 41787}
MOUNTS = ("5/1", "6/-1")


def b_changes(book, codes):
    """Output only B differences. Use words ending at each seventh new receipt."""
    last = R["reading"](R["BEGIN"])[1]
    ticks, word = 0, bytearray()
    changes = []
    for byte in book:
        word.append(byte)
        if byte < 3:
            continue
        ticks += 1
        if (ticks - 1) % 14 == 0:
            word.clear()
        elif (ticks - 1) % 14 == 7:
            b = codes[bytes(word)]
            changes.append((b - last) % 3)
            last = b
    assert ticks == 1 + 14 * len(changes)
    return tuple(changes)


def predict(original, rotated):
    return tuple((a - b) % 3 for a, b in zip(original, rotated, strict=True))


def neighbours(ledger):
    """Count the three incoming records at funded ends, delimited by buyer receipts."""
    leaves = LAB["CREW"][1:]
    purchases = 0
    incoming = Counter()
    receipts = []
    for u, v, *_ in ledger:
        if v in leaves:
            assert u == N
            incoming[v] += 1
        elif v != N:
            assert u in leaves
            purchases += 1
            if (purchases - 1) % 28 == 0:
                receipts.append(tuple(incoming[leaf] for leaf in leaves))
                incoming.clear()
    assert not incoming and purchases == 1 + 28 * 532
    assert sum(receipts[0]) == 1  # commissioning
    return tuple(receipts[1:])


def imbalance(residues):
    """W was paid at commissioning. Complete turns drop out of all differences."""
    first = 1
    for residue in residues:
        yield tuple(int((k - first) % 3 < residue) for k in range(3))
        first = (first + residue) % 3


def check():
    raw = decompress((HERE / "rotation.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "13700657fad8de85bb30dd58e2d670df08b5be4bffbde4b746c906c5b2ec40eb"
    )
    data = json.loads(raw)
    decoder = R["table"]()
    codes = {w: R["reading"](s)[1] for w, s in decoder.items()}
    changes = {
        (arm, site): b_changes(bytes.fromhex(data[arm][site]["words"][str(N)]), codes)
        for arm, site in product(COUNTS, MOUNTS)
    }
    forecasts = {
        (site, arm): predict(changes["original", site], changes[arm, other])
        for site, other in (MOUNTS, MOUNTS[::-1])
        for arm in ("forward", "reverse")
    }

    # Only after prediction, check the declared pairing and both sides of each payment.
    base = data["original"]["pairs"]
    assert base[:4] == ["ZN", "NZ", "NZ", "ZN"]
    assert base[4:20] == [d + e for d, e in product("WPZZ", repeat=2)]
    assert base[20:] == [
        a + b for word in product("NWPZ", repeat=4) for a, b in (word[:2], word[2:])
    ]
    _, later, _ = R["TEST"]["local_reader"]()
    labs = LAB["read"]("books.json.gz")
    counts = {}
    endpoints = {}
    for arm, shift in (("original", 0), ("forward", 1), ("reverse", -1)):

        def rotate(letter):
            return "N" if letter == "N" else "WPZ"[("WPZ".index(letter) + shift) % 3]

        pairs = data[arm]["pairs"]
        assert pairs == [rotate(d) + rotate(e) for d, e in base]
        for site in MOUNTS:
            record = data[arm][site]
            answers = tuple(
                R["decode"](bytes.fromhex(record["words"][str(N)]), decoder)
            )
            ledger = []
            R["audit"](
                labs[site],
                record,
                pairs,
                answers,
                later,
                payment_count=COUNTS[arm],
                ledger=ledger,
            )
            counts[arm, site] = neighbours(ledger)
            series = [R["reading"](R["BEGIN"])] + [R["reading"](s) for s, _ in answers]
            endpoints[arm, site] = tuple(pairwise(series))
            assert len(series) == 533
            for ((a, b), (x, y)), c, t in zip(
                pairwise(series), changes[arm, site], counts[arm, site], strict=True
            ):
                assert (y - b) % 3 == c and (a - x) % 3 == sum(t) % 3

    results = {}
    for site in MOUNTS:
        triples = counts["original", site]
        actual = tuple(sum(r) % 3 for r in triples)
        assert changes["original", site][:4] == (0,) * 4
        assert triples[0] != triples[2]
        assert tuple(map(sum, zip(*triples[:2]))) == tuple(map(sum, zip(*triples[2:4])))
        assert actual[:4] == (2, 1, 1, 2)
        assert forecasts[site, "forward"] == actual
        expected = tuple(imbalance(forecasts[site, "forward"]))
        assert expected == tuple(tuple(t - min(r) for t in r) for r in triples)
        # Even the complete pair of endpoint reports misses one full turn.
        for arm in ("original", "forward"):
            assert (
                endpoints[arm, site][5] == endpoints[arm, site][12] == ((1, 1), (1, 0))
            )
        assert triples[5] == (12, 12, 12) and triples[12] == (11, 11, 11)
        failures = {
            i for i, t in enumerate(actual) if forecasts[site, "reverse"][i] != t
        }
        assert failures == {i for i, p in enumerate(base) if p.count("N") == 1}
        assert len(failures) == 196
        results[site] = (len(actual), len(failures), triples[:4], dict(Counter(actual)))
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Intervals, reversed errors, opening receipts and counts by residue", check())
