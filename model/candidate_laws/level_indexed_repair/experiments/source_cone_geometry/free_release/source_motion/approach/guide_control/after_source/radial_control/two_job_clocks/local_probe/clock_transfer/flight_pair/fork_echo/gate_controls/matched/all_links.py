"""Check fixed one-way transit times, including passive third-station records."""

from fractions import Fraction
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
SCALE = 2**24


def prepare(graph, clocks):
    signed = {a: b for b, ps in graph.items() for a in ps if a[0] != b[0]}
    reverse = {b: a for a, b in signed.items()}
    # A paired transfer has one unknown issue date and one receipt date later
    # by d. Boundary words with only one enrolled end keep their own dates.
    start = {v: reverse.get(v, v) for v in graph}
    endpoint = {v: int(v in reverse) for v in graph}
    prior = {v: {} for v in start.values()}
    for v, ps in graph.items():
        for p in ps:
            earlier, later = start[p], start[v]
            step = endpoint[p] - endpoint[v]
            if earlier == later:
                assert step == -1
            else:
                prior[later][earlier] = max(prior[later].get(earlier, -1), step)
    order = list(TopologicalSorter(prior).static_order())
    anchors = {}
    for ch, series in enumerate(clocks):
        for j, node in enumerate(series, 1):
            assert node in reverse and start[node] not in anchors
            anchors[start[node]] = (ch, j)
    return graph, signed, start, endpoint, prior, order, anchors


def check(instrument, delay, shifts, *, return_dates=False):
    graph, signed, start, endpoint, prior, order, anchors = instrument
    leg = int(delay * SCALE)
    assert leg == delay * SCALE and len(order) < leg
    dates, roots = {}, {}
    for u in order:
        earliest, parent = max(
            ((dates[p] + step * leg + 1, p) for p, step in prior[u].items()),
            default=(-2 * len(graph) * SCALE, None),
        )
        roots[u] = roots[parent] if parent is not None else None
        dates[u] = earliest
        if u in anchors:
            ch, j = anchors[u]
            target = int((j - shifts[ch]) * SCALE) - leg
            if earliest > target:
                v = roots[u]
                before, counter = anchors[v]
                # Every edge contributes an integer multiple of d for its
                # endpoint offsets plus one positive ordering margin. Removing
                # those margins gives a strict lower bound from the signed path.
                span = earliest - dates[v]
                whole, length = divmod(span, leg)
                assert 0 < length <= len(order)
                assert dates[v] + whole * leg >= target
                return ((before, counter), (ch, j), whole)
            dates[u] = target
            roots[u] = u
    full = {v: dates[start[v]] + endpoint[v] * leg for v in graph}
    assert all(full[p] < full[v] for v, ps in graph.items() for p in ps)
    assert all(full[b] - full[a] == leg for a, b in signed.items())
    assert all(
        dates[u] + leg == (j - shifts[ch]) * SCALE for u, (ch, j) in anchors.items()
    )
    if return_dates:
        return {event: Fraction(t, SCALE) for event, t in full.items()}
    return None


def purchased(sample, book, record, roster, report):
    # A cut on all five recorded homes, followed by their actual new words.
    # Only pairs with both ends in this enrolled set receive a fitted transit.
    old = {h: book["prior"][h] for h in record["cut"]}
    suffix = {}
    for h, j in record["cut"].items():
        ordinary = bytes.fromhex(record["ordinary"][h])
        n = j - len(bytes.fromhex(old[h]))
        suffix[h] = ordinary[:n].hex() + report[h]
    graph, pages = R["ECHO"]["FLIGHT"]["FORK"]["history"](
        dict(prior=old, words=suffix), roster
    )
    _, _, y, f, o = sample["members"]

    def received(h, sender):
        op = 3 + roster[str(h)]["incoming"].index(sender)
        opening = len(bytes.fromhex(old[str(h)]))
        return [
            (h, j)
            for j, word in enumerate(pages[h], 1)
            if j > opening and word % 8 == op
        ]

    return prepare(graph, (received(o, sample["clocks"][str(o)]), received(y, f)))


def crossing(table, x1, f1):
    # Source 8 issues the X pilot before its payment to W. W receives it
    # before F's payment to W, which F issues before its first pilot to Y.
    signed = table[2]
    reverse = {b: a for a, b in signed.items()}
    first, last = reverse[x1], reverse[f1]
    early = [b for b in signed if b[0] == last[0] and b < last]
    candidates = [
        (a, b)
        for a in signed
        if a[0] == first[0] and a > first
        for b in early
        if signed[a][0] == signed[b][0] and signed[a] < signed[b]
    ]
    assert candidates
    a, b = min(candidates)
    return first, a, b, last


def main():
    bank = R["load"](HERE.parents[2] / "books.json.gz")["14"]
    shifts = (0, Fraction(1, 4), Fraction(1, 2))
    delays = (Fraction(1, 64), Fraction(1, 8))
    original = groups = words = tickets = 0
    equal_phase = []
    for arms in bank["trials"].values():
        for panel in arms.values():
            for book in panel["runs"].values():
                table, (K, F), _ = R["catalog"](book, bank["roster"], panel)
                X = R["receipts"](table, 15, 8)
                assert crossing(table, X[0], F[0])
                instrument = prepare(table[0], (K, F, X))
                for delay in delays:
                    assert check(instrument, delay, shifts) is None
                    problem = check(
                        instrument, delay, (0, Fraction(1, 2), Fraction(1, 2))
                    )
                    assert problem is not None
                    equal_phase.append(problem)
                original += 1
                words += len(instrument[0])
                tickets += len(instrument[1])
    print(original, "complete histories;", words, "words;", tickets, "matched tickets.")
    print("First contradiction with simultaneous X and F pilots:", equal_phase[0])
    for gate in (21, 32, 39, 73):
        raw = R["load"](HERE / f"gate-{gate}-14.json.gz")
        for label, record in raw.items():
            guide, occ, pat, control = label.split("/")
            sample = bank["trials"][guide][occ]
            book = sample["runs"][f"{pat}/{control}"]
            for report in record["reports"]:
                instrument = purchased(sample, book, record, bank["roster"], report)
                for delay in delays:
                    assert check(instrument, delay, shifts[:2]) is None
                groups += 1
    print(
        groups,
        "five-home purchased histories; both timings replay every causal comparison.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
