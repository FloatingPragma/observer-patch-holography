"""Can all other events keep the same exact dates in two distinct timing accounts?"""

from collections import Counter, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "common.py"))
F, R, P, B = A["F"], A["R"], A["P"], A["B"]


def order(words):
    """All local journal neighbours and all matched internal issue-receipt pairs."""
    pred = {
        (u, i): [(u, i - 1)] if i else []
        for u, page in words.items()
        for i in range(len(page))
    }
    for u, page in words.items():
        for v in set(page).intersection(words):
            sent = [i for i, d in enumerate(page) if d == v]
            got = [j for j, d in enumerate(words[v]) if d == -u]
            for i, j in zip(sent, got, strict=True):
                pred[v, j].append((u, i))
    succ = {e: [] for e in pred}
    count = {}
    for e, parents in pred.items():
        count[e] = len(parents)
        for a in parents:
            succ[a].append(e)
    ready = deque(e for e, n in count.items() if not n)
    sequence = []
    while ready:
        a = ready.popleft()
        sequence.append(a)
        for e in succ[a]:
            count[e] -= 1
            if not count[e]:
                ready.append(e)
    assert len(sequence) == len(pred)
    return sequence, pred


def assign(sequence, pred, pins):
    """Use identical rational dates on all unpinned entries. Verify each edge twice."""
    scale = len(pred) + 1
    dates = {}
    for e in sequence:
        lo = max((max(dates[a]) for a in pred[e]), default=-scale) + 1
        if e in pins:
            times = tuple(n * scale for n in pins[e])
            if min(times) < lo:
                return None
            dates[e] = times
        else:
            dates[e] = (lo, lo)
    for e, parents in pred.items():
        for a in parents:
            assert dates[a][0] < dates[e][0] and dates[a][1] < dates[e][1]
    return dates


def compare(row, untagged, other=None):
    raw = row["cuts"]["zero"]
    assert A["strip"](raw) == untagged
    ev = A["decode"](row, raw)
    words = A["directions"](ev)
    assert len(words) == 17
    sequence, pred = order(words)
    # Pin both clocks at the registered equal-rate, half-period-offset choice.
    # One unit here is 1/32 of F's pilot period.
    pins = {}
    for u, v, offset in ((F, P, 0), (R, F, 16)):
        n = 0
        for i, d in enumerate(words[u]):
            if d == -v:
                n += 1
                pins[u, i] = (32 * n + offset,) * 2
    one, two = (A["anchors"](ev, delta) for delta in (1, 2))
    assert one.keys() == two.keys()
    doubles = {}
    if other is not None:
        assert A["strip"](other["cuts"]["zero"]) == untagged
        alt = A["decode"](other, other["cuts"]["zero"])
        for delta, marks in enumerate((one, two), 1):
            for e, t in A["anchors"](alt, delta).items():
                assert marks.setdefault(e, t) == t
        for u in (F, R):
            bydate = {}
            for e, t in one.items():
                if e[0] == u and (
                    words[u][e[1]] == F if u == R else words[u][e[1]] == -R
                ):
                    bydate.setdefault(t, []).append(e)
            for ties in bydate.values():
                assert len(ties) <= 2
                if len(ties) == 2:
                    doubles[min(ties)] = -3
                    doubles[max(ties)] = 3
    diff = set()
    brackets = []
    for e in one:
        u, i = e
        pin = (4 * one[e] + doubles.get(e, 0), 4 * two[e] + doubles.get(e, 0))
        assert pins.setdefault(e, pin) == pin
        if pin[0] != pin[1]:
            assert u == F and abs(words[u][i]) == R
            diff.add(e)
        if u == F and words[u][i] == R:
            t = words[F][:i].count(-P)
            assert words[F][i - 2 : i + 2] == [-P, P, R, B]
            assert pin == (32 * t + 12, 32 * t + 8)
            assert pins.setdefault((F, i - 1), (32 * t + 4,) * 2) == (32 * t + 4,) * 2
            assert pins.setdefault((F, i + 1), (32 * t + 14,) * 2) == (32 * t + 14,) * 2
            brackets.append((i, t))
    for e in one:
        u, i = e
        if u == R and words[u][i] == F:
            assert pins[e][0] == pins[e][1] and pins[e][0] % 32 in (17, 20, 23)
        if u == F and words[u][i] == -R:
            assert pins[e][1] % 32 in (25, 28, 31)
    assert len(brackets) == len(row["authored"]) // 2
    assert len(diff) == (2 if other is None else 3) * len(brackets)
    dates = assign(sequence, pred, pins)
    assert dates is not None and {e for e, (x, y) in dates.items() if x != y} == diff
    # The actual matched tags, including both end directions, have the
    # stipulated durations. A tagged payment is identified at its first use.
    checked = 0
    for e in one:
        for a in pred[e]:
            if a in one and a[0] != e[0]:
                assert tuple(dates[e][k] - dates[a][k] for k in (0, 1)) == (
                    4 * (len(pred) + 1),
                    8 * (len(pred) + 1),
                )
                checked += 1
    assert checked == len(diff)
    # A hypothesized preceding issue late enough to distinguish the choices
    # must accept only the short one. Test the converse with the next issue.
    i, t = brackets[0]
    for offset, ok in ((-1, 0), (1, 1)):
        for col in (0, 1):
            control = {e: (pair[col],) * 2 for e, pair in pins.items()}
            control[F, i + offset] = (32 * t + 10,) * 2
            assert (assign(sequence, pred, control) is not None) == (col == ok)
    return len(sequence), brackets


def main():
    rows = A["load"](HERE.parent / "survey.json.gz")
    tally = Counter()
    for rev in (0, 1):
        for gap in (2, 4):
            for arm in ("first_two", "three"):
                stem = f"{rev}/{gap}/{arm}/"
                plain = rows[stem + "plain"]["cuts"]["zero"]
                for wait in ("prompt", "period"):
                    n, brackets = compare(rows[stem + wait], plain)
                    assert brackets == (
                        [(46, 8)]
                        if arm == "first_two"
                        else [(46, 8), (46 + 6 * gap, 8 + gap)]
                    )
                    tally.update(
                        histories=1,
                        requests=len(brackets),
                        entries=n,
                        changed=2 * len(brackets),
                    )
                compare(rows[stem + "prompt"], plain, rows[stem + "period"])
    assert tally == dict(histories=16, requests=24, entries=457984, changed=48)
    print(tally)
    print(
        "Each of eight openings also fits both waits on one unmarked timeline per duration."
    )
    print(
        "Both accounts keep every untagged date, both neighbouring issues and all reflector dates fixed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
