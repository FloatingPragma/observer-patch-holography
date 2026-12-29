"""Read both local parity settings on each positively identified source ticket."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from math import log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAGES = HERE.parents[1]
REPLAY = run_path(str(PAGES / "read.py"))
ARMS = ("00", "01", "10", "11")


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def settings(frames, w, peer, roster, start):
    """Join the two ordered ends of the same outward tickets in each release."""
    left, right = start
    pairs = []
    for words in frames:
        issued, received = [], []
        for word in bytes.fromhex(words.get(str(w), "")):
            op = word % 8
            if op >= 3:
                left += 1
            elif roster[str(w)]["doors"][op] == peer:
                issued.append((left % 2, word >> 3))
        for word in bytes.fromhex(words.get(str(peer), "")):
            op = word % 8
            if op >= 3:
                right += 1
                if roster[str(peer)]["incoming"][op - 3] == w:
                    received.append((right % 2, word >> 3))
        for (x, m), (y, n) in zip(issued, received, strict=True):
            assert m == n
            pairs.append(f"{x}{y}")
    return pairs, (left, right)


def source_books():
    src = load(PAGES.parent / "books.json.gz")["2"]
    aperture = load(PAGES.parent / "aperture/books.json.gz")["2"]
    panels = load(PAGES / "books.json.gz")
    controls = load(PAGES / "held.json.gz")
    return src, aperture, panels, controls


def first_report(src, panel, arm, mode, roster):
    setting = panel["settings"][mode]
    reader = REPLAY["Reader"](setting["marks"], roster)
    row = setting["arms"][arm]
    for stage in (src["cases"][arm]["pre"], src["cases"][arm]["probe"], row["call"]):
        reader.follow(stage)
    for stage in row["stages"][:9]:
        reader.follow(stage["words"])
    return reader


def initial_credits(src, panel, arm, mode, w, p):
    reader = first_report(src, panel, arm, mode, panel["roster"])
    assert reader.credit[w] == 1
    return reader.credit[w], reader.credit[p]


def information(arms):
    joint = Counter(arms)
    left = Counter(a[0] for a in arms)
    right = Counter(a[1] for a in arms)
    n = len(arms)
    # All relative pairings of the two same lists have the product marginals.
    control = Counter(x[0] + y[1] for x in arms for y in arms)
    for a in ARMS:
        assert control[a] == left[a[0]] * right[a[1]]
    divergence = sum(k / n * log(Fraction(k * n, control[a])) for a, k in joint.items())
    return [joint[a] for a in ARMS], divergence


def compare(late, early):
    p = [Fraction(late.count(a), len(late)) for a in ARMS]
    q = [Fraction(early.count(a), len(early)) for a in ARMS]
    ratios = [x / y for x, y in zip(p, q, strict=True)]
    odds = ratios[0] * ratios[3] / (ratios[1] * ratios[2])
    divergence = sum(x * log(y) for x, y in zip(p, ratios, strict=True))
    return odds, divergence


def main():
    src, aperture, panels, held = source_books()
    new = load(HERE / "books.json.gz")
    tested = 0
    for width, panel in panels.items():
        original = held[width]
        first_pages = REPLAY["infer"](panel, original, src, aperture)["both"]
        w = panel["path"][len(panel["path"]) // 2]
        p = panel["roster"][str(w)]["doors"][1]
        assert p == original["flights"]["00"]["vacancy"]["target"]
        reference = None
        for arm in ARMS:
            start = initial_credits(src, panel, arm, "both", w, p)
            frames = [words for _, words in original["flights"][arm]["shots"]]
            pairs, end = settings(frames, w, p, panel["roster"], start)
            if reference is None:
                reference = pairs, end
            assert (pairs, end) == reference
        pairs, end = reference
        expanded = original["roster"] | new[width]["extra_roster"]
        baseline = [row[1] for row in original["flights"]["00"]["shots"]] + new[width][
            "later"
        ]
        sequences = {}
        totals = {}
        for mode, stream in (("ordinary", baseline), ("early", new[width]["early"])):
            journal = first_report(src, panel, "00", "both", expanded)
            pilot = new[width]["pilot"][mode]
            if mode == "early":
                journal.follow(pilot)
            for phase in ("first", "next"):
                before = (journal.credit[w], journal.credit[p])
                cut = stream[:24] if phase == "first" else stream[24:]
                assert len(cut) == 24
                # Validate all internal tickets and original retained pages,
                # including the later launches and the early-grant control.
                for words in cut:
                    journal.follow(words)
                block, finish = settings(cut, w, p, expanded, before)
                assert finish == (journal.credit[w], journal.credit[p])
                sequences[mode + " " + phase] = block
                if mode == "ordinary" and phase == "first":
                    assert (block, finish) == reference
            if mode == "ordinary":
                journal.follow(pilot)
            totals[mode] = journal.credit
        assert totals["ordinary"] == totals["early"]
        for name, block in sequences.items():
            counts, mutual = information(block)
            actual = new[width]["outputs"][name]
            assert len(actual) == len(block)
            tested += len(actual)
            for arm, report in zip(block, actual, strict=True):
                pages = first_pages[arm][1]
                assert report == pages
                assert "".join(str(stamp - 1) for _, stamp in report) == arm
            shifted = [a[0] + b[1] for a, b in zip(block, block[1:] + block[:1])]
            print(
                width,
                name,
                counts,
                f"I={mutual:.9f}",
                "rotated",
                information(shifted)[0],
            )
        controls = {
            "3": (Fraction(9, 4), Fraction(32, 63)),
            "5": (Fraction(8, 5), Fraction(28, 45)),
        }
        for phase, expected in zip(("first", "next"), controls[width], strict=True):
            odds, divergence = compare(
                sequences["ordinary " + phase], sequences["early " + phase]
            )
            assert odds == expected and divergence > 0
            print(
                width, phase, f"D(late || early)={divergence:.9f}", "odds ratio", odds
            )
        assert len(pairs) == 17
    assert tested == 146


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
