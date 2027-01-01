"""Compare short and long commands without being told the command family."""

from collections import Counter
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
B = run_path(str(HERE.parent / "blind/read.py"))
O = R["O"]
DRIVEN = run_path(str(HERE / "driven.py"))


def compare(reader, driven, lab, chart, key, stats):
    sites = lab["sites"]
    p, h, d, s, x, f, y = sites
    run = lab["runs"][key]
    totals, dates, fast = R["contacts"](sites, chart, run["words"], 104)
    i, j = (dates.index(q) for q in (41, 81))
    left, right = totals[i : i + 8], totals[j : j + 8]
    word = bytes.fromhex(run["words"][str(p)])
    intake = [tuple(g) for keep, g in groupby(word, lambda op: op >= 3) if keep]
    questions = []

    def from_fast(q):
        bit = 3 + chart[p][1].index(f) in intake[dates.index(q)]
        questions.append((q, bit))
        return bit

    def answer(k):
        return fast[i + k] if k < 8 else fast[j + k - 8]

    pred = reader.extended(left, right, answer, from_fast)
    continuing = pred is None
    if continuing:
        assert not questions
        assert all(R["SAMPLE"](w) in reader.index for w in (left, right))
        pred = driven(left, right, answer, from_fast)
    n, nf, nh, ns = pred
    ((q0, m0),) = R["marks"](run, chart, p, h, 41, 48)
    forecast = [
        (q0 + 8 * k + nh - ns, m0 + 3 * k)
        for k in range(4, 10)
        if 89 <= q0 + 8 * k + nh - ns <= 104
    ]

    # Test against the hidden issues and direct clock records.
    size = int(key.split("-")[1]) if "-" in key else int(key[3:] or 0)
    doors = [chart[p][0][t % 3] for t in range(size)]
    assert pred == (j - i, *(doors.count(u) for u in (f, h, s)))
    assert len(forecast) == 2 and forecast == R["marks"](run, chart, p, h, 89, 104)
    stats["reports"] += len(forecast)
    assert continuing == (key[0] in "UW")
    if continuing:
        assert len(questions) == 8
        DRIVEN["verify_opening"](sites, chart, key, doors, intake, fast)
        stats["continuing"] += 1
        return None
    ((q, bit),) = questions
    wrong = reader.extended(left, right, answer, lambda _: not bit)
    assert abs(wrong[0] - n) == 8 and abs(sum(wrong[1:]) - size) == 24
    stats["extra" if size >= 24 else "short"] += 1

    # Confirm both stable endpoint responses including the unqueried F receipts.
    for start, strip in ((i, left), (j, right)):
        phase = reader.phase(R["SAMPLE"](strip), lambda k: fast[start + k])
        assert reader.totals[phase] == strip
        assert reader.bits[phase[1]] * 2 == fast[start : start + 8]
    return (left, right, fast[i : i + 8], fast[j : j + 8], q, forecast), bit, pred


def audit():
    stats = Counter()
    panels = [
        ("free", R["DIST"] / "single.json.gz", O["S"]["DIGEST"]),
        ("short", R["DIST"] / "offset/books.json.gz", O["DIGEST"]),
        ("added", HERE / "books.json.gz", R["DIGEST"]),
    ]
    panels.extend(
        (name, B["HERE"] / (name + ".json.gz"), digest)
        for name, digest in B["DIGESTS"].items()
    )
    results, rules = {}, {}
    for panel, path, digest in panels:
        for lab in O["archive"](path, digest):
            p = lab["sites"][0]
            chart = {int(k): v for k, v in lab["chart"].items()}
            reader = R["CLOCK"]["Reader"](lab["sites"], chart)
            if p not in rules:
                rules[p] = DRIVEN["build"](
                    lab["sites"], chart, set(reader.totals.values())
                )
            for key in lab["runs"]:
                if panel == "free" and key not in ("E30", "G43", "J33"):
                    continue
                results[p, panel, key] = compare(
                    reader, rules[p], lab, chart, key, stats
                )
                if panel in B["DIGESTS"]:
                    payments, _ = B["V"]["replay"](lab, chart, key)
                    stats["payments"] += payments
    for p, q in ((662994, 59), (1728332, 60)):
        short = results[p, "added", "E301"]
        long = results[p, "edge", "B30-25"]
        assert short[0] == long[0] and short[0][4] == q
        assert short[1:] == (False, (40, 1, 0, 0))
        assert long[1:] == (True, (32, 9, 8, 8))
        print(p, q, short[2], long[2], short[0][-1])
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(audit())
