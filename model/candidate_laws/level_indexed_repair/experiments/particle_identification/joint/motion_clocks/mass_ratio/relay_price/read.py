"""Predict the original science books from positive receipts on diagnostic siblings."""

from collections import defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
SCI = HERE.parents[1]
READ = runpy.run_path(str(SCI / "read.py"))
FF, LF, FL, LL = (False, False), (True, False), (False, True), (True, True)


def late(scan, roster, relay, listener):
    assert scan["relay"] == relay
    witness, marker = scan["witness"], scan["marker"]
    raw = defaultdict(str)
    for frame in scan["frames"]:
        for home, words in frame.items():
            raw[home] += words
    local, paid = READ["read_books"](raw, roster)
    assert all(to is not None and tag == 0 for _, to, tag in paid)
    assert local[relay][0] == ("out", listener, 0)
    assert all(direction == "out" for direction, _, _ in local[relay])
    assert (
        paid[relay, listener, 0]
        == paid[relay, witness, 0]
        == paid[marker, witness, 0]
        == 1
    )
    assert len(local[marker]) == 3 and all(e[0] == "out" for e in local[marker])
    senders = tuple(
        peer for direction, peer, tag in local[witness] if direction == "in"
    )
    assert len(local[witness]) == 2 and set(senders) == {relay, marker}
    return senders[0] == marker


def science(row, roster, listeners, pilot, source, distributor):
    raw = row["data"]["words"]
    local, _ = READ["read_books"](raw, roster)
    answers = []
    for relay, who in listeners:
        answers.append(READ["listen"](raw[str(who)], roster[str(who)][1], pilot, relay))
    if not row["science"]:
        assert answers == [[], []] and source not in local
        return None
    e = READ["dates"](local[source], "out", distributor)
    assert [n for n, tag in e] == [1, 3]
    for answer in answers:
        assert [tag for n, tag in e] == [tag for n, tag in answer]
    return tuple(a[0][0] for a in answers), tuple(a[1][0] - a[0][0] for a in answers)


def test(menu):
    assert set(menu) == {FF, FL, LF, LL}
    start, base = menu[FF][0]
    assert all(menu[key][0][0] == start for key in (LF, FL))
    left, right = menu[LF][0][1], menu[FL][0][1]
    assert right[0] == base[0] and left[1] == base[1]
    gain = left[0] - base[0], right[1] - base[1]

    def excess(code):
        return tuple(k * g for k, g in zip(code, gain, strict=True))

    def correct(obs, code):
        return tuple(o - e for o, e in zip(obs, excess(code), strict=True))

    prediction = tuple(b + g for b, g in zip(base, excess(LL), strict=True))
    assert (start, prediction) == menu[LL][0]
    assert (start, base, gain, prediction) == ((2, 2), (3, 3), (4, 4), (7, 7))
    assert all(
        correct(reading[1], code) == base for code, (reading, scans) in menu.items()
    )

    # Pair just one of the science arm's two sensors with an opposite sibling.
    # References contain the actual local reports used to build these codes.
    held, own = menu[LL]
    for j, other, expected in ((0, FL, (7, 3)), (1, LF, (3, 7))):
        swapped = list(own)
        swapped[j] = menu[other][1][j]
        wrong = tuple(late(*args) for args in swapped)
        assert correct(held[1], wrong) == expected
    assert all(
        Fraction(*correct(reading[1], code)) == 1 for code, (reading, _) in menu.items()
    )


def main():
    panels = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    books = json.loads(gzip.decompress((SCI / "books.json.gz").read_bytes()))
    d, hl, left, p, right, hr = books["ring"]
    listeners = ((hl, left), (hr, right))
    count = blank_count = 0
    for priority, (panel, trials, roster) in enumerate(
        zip(panels, books["arms"], books["rosters"], strict=True)
    ):
        assert panel["priority"] == priority
        menus = defaultdict(dict)
        blanks = set()
        for i, (entry, trial) in enumerate(zip(panel["entries"], trials, strict=True)):
            assert entry["index"] == i
            scans = [
                (s, panel["roster"], h, who)
                for s, (h, who) in zip(entry["scans"], listeners, strict=True)
            ]
            code = tuple(late(*args) for args in scans)
            result = science(trial, roster, listeners, p, books["source"], d)
            if result is None:
                assert code not in blanks
                blanks.add(code)
            else:
                menu = menus[tuple(trial["bits"])]
                assert code not in menu
                menu[code] = result, scans
        assert len(blanks) == 4 and len(menus) == 3
        for menu in menus.values():
            test(menu)
        count += len(menus)
        blank_count += len(blanks)
    assert (count, blank_count) == (6, 8)
    print(
        "6 held two-listener predictions passed; second pulses at (9,9) following (2,2)."
    )
    print(
        "All 24 corrected intervals (3,3); 12 wrong-sibling pairings leave (7,3) or (3,7); 8 clock-only blanks."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
