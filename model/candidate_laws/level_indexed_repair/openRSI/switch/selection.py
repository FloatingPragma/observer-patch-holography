"""Two reports per copy suffice for unpaired U57 sampling at 16."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
TRANSFER = run_path(str(HERE / "contact.py"))["LOOP"] / "local/transfer"
READ = run_path(str(TRANSFER / "read.py"))
LABELS = ("A", "B", "C", "D", "E")
DATES = tuple((j, j + w) for j in (240, 241, 242) for w in (0, 1))


def relay(r91, r92):
    return {
        (239, 240): "A",
        (239, 241): "B",
        (240, 241): "C",
        (239, 242): "D",
        (240, 242): "D",
        (240, 243): "E",
    }[r91, r92]


def low(q92, q94):
    return q92 <= 140 and q94 == 146


def high(q89, q92):
    return q89 == 136 and q92 == 141


def recover(histogram, u, v):
    """Five relative frequencies from 29 and two yes fractions from separate 75 batches."""
    a, b, c, d, e = (histogram[k] for k in LABELS)
    if (
        min(a, b, c, d, e) < 0
        or a + b + c + d + e != 1
        or not (a <= u <= a + b and c <= v <= c + d)
    ):
        raise ValueError("Incompatible frequencies")
    return (a, a + b - u, u - a + c, d - v + c, v - c, e)


def validate(row, launch):
    r, arrival, reply = READ["dates"](row, launch)
    w, x = reply - arrival, arrival - r - 1
    assert r in (239, 240) and w in (0, 1) and x in (0, 1)
    R, Q = (READ["reports"](row["16/" + peer]["events"]) for peer in ("29", "75"))
    assert R[91] == r and R[92] == reply and Q[87] == 130
    assert low(Q[92], Q[94]) == ((r, w) == (239, 0))
    assert high(Q[89], Q[92]) == ((r, w) == (240, 0))
    assert (Q[89] < 136) == (r == 239)
    return r, w, x


def assigned(cases, reverse):
    """Use one pair of chosen reports per command. Keep the reference books sealed."""
    labels, yes, sizes = Counter(), Counter(), Counter()
    groups = {}
    for key, row in cases.items():
        s, m, z, x, y = map(int, key.split("/"))
        group = (
            "R" if (x == (z == 1 and m < 2)) != reverse else ("U" if z == 0 else "V")
        )
        groups[key] = group
        sizes[group] += 1
        peer = "29" if group == "R" else "75"
        events = row["16/" + peer]["events"]

        def get(j):
            return READ["select"](events, "credit", 1, j)["latestForeignCredit"]

        if group == "R":
            labels[relay(get(91), get(92))] += 1
        elif group == "U":
            yes[group] += low(get(92), get(94))
        else:
            yes[group] += high(get(89), get(92))
    assert sizes == {"R": 36, "U": 18, "V": 18}
    histogram = Counter({k: F(n, sizes["R"]) for k, n in labels.items()})
    predicted = recover(histogram, F(yes["U"], sizes["U"]), F(yes["V"], sizes["V"]))
    return groups, tuple(a * 36 for a in predicted)


def held(cases, launch, reverse):
    groups, prediction = assigned(cases, reverse)
    freq = {j: Counter() for j in "RUV"}
    dates, bids, covered = Counter(), Counter(), set()
    for key, row in cases.items():
        r, w, x = validate(row, launch)
        h = groups[key]
        freq[h][r, w] += 1
        bids[h] += x
        if h == "R":
            dates[r + 1 + x, r + 1 + x + w] += 1
            covered.add((r, w, x))
    assert len(covered) == 8
    assert freq["R"] == freq["U"] + freq["V"] and freq["U"] == freq["V"]
    assert tuple(bids[k] for k in "RUV") == ((24, 0, 12) if reverse else (12, 18, 6))
    assert prediction == tuple(dates[k] for k in DATES)
    assert prediction == ((1, 5, 3, 13, 2, 12) if reverse else (1, 9, 3, 17, 2, 4))


def controls(cases, launch):
    # Ordered reports on every local credit. A hypothetical one-read
    # protocol may choose any of these, including non-return contacts.
    R, Q, latent = {}, {}, {}
    for key, row in cases.items():
        t = key.replace("/", "")
        latent[t] = validate(row, launch)
        for peer, dest in (("29", R), ("75", Q)):
            ticks = [p for p in row["16/" + peer]["events"] if p["kind"] == "credit"]
            assert [p["clock"]["credit"] for p in ticks] == list(
                range(242 + launch, 269 + launch)
            )
            dest[t] = tuple(p["latestForeignCredit"] for p in ticks)

    def same_single(table, keys):
        left, right = keys[:2], keys[2:]
        for i in range(27):
            assert sorted(table[t][i] for t in left) == sorted(
                table[t][i] for t in right
            )

    def tags(keys):
        return sorted(latent[t][:2] for t in keys)

    def truth(keys):
        return sorted((r + 1 + x, r + 1 + x + w) for r, w, x in map(latent.get, keys))

    twins = ("00001", "11110", "00011", "11000")
    same_single(R, twins)
    assert sorted(Q[t] for t in twins[:2]) == sorted(Q[t] for t in twins[2:])
    assert tags(twins[:2]) == tags(twins[2:])
    assert truth(twins[:2]) != truth(twins[2:])

    # Hidden choices of w at fixed complete R transcript for either value of r.
    for r, zero, one in ((239, "00010", "00001"), (240, "11010", "12000")):
        assert R[zero] == R[one]
        assert latent[zero] == (r, 0, 1) and latent[one] == (r, 1, 0)

    probes = ("01000", "12100", "02100", "11000")
    targets = ("00001", "12000", "00001", "11010")
    same_single(Q, probes)
    assert sorted(Q[t][8:] for t in probes[:2]) == sorted(Q[t][8:] for t in probes[2:])
    assert tags(probes[:2]) == tags(targets[:2])
    assert tags(probes[2:]) == tags(targets[2:])
    assert sorted(R[t] for t in targets[:2]) == sorted(R[t] for t in targets[2:])
    assert truth(targets[:2]) != truth(targets[2:])

    # With a first Q reading before index 8, any one subsequent reading
    # can be defeated while r remains 239 and the full R record stays fixed.
    assert latent["00000"][:2] == (239, 0)
    for key in ("00001", "10000"):
        assert latent[key][:2] == (239, 1)
        assert Q[key][:8] == Q["00000"][:8]
    for j in range(27):
        assert Q["00000"][j] in {Q[t][j] for t in ("00001", "10000")}


def check():
    counts = Counter()
    for series in READ["ARCHIVES"]:
        for panels in READ["load"](series).values():
            for e, cases in panels.items():
                for key, row in cases.items():
                    r, w, x = validate(row, int(e))
                    assert x == int(key.split("/")[-2])
                    hist = Counter([relay(r, r + 1 + x + w)])
                    dist = recover(
                        hist, int((r, w) == (239, 0)), int((r, w) == (240, 0))
                    )
                    assert dist == tuple(
                        int(k == (r + 1 + x, r + 1 + x + w)) for k in DATES
                    )
                    counts[series] += 1
                if series == "contacts":
                    held(cases, int(e), False)
                    held(cases, int(e), True)
                    controls(cases, int(e))
    assert counts == {"contacts": 288, "direct": 48, "cross": 32}
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
    print(
        "Two disjoint-batch selections checked per panel, including both lower bounds."
    )
