"""Bracket a free flight by the fork observer's own paid receipts."""

from collections import defaultdict
from fractions import Fraction
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "return_pilot"
READER = run_path(str(PILOT / "read.py"))
OPTICS = READER["OPT"]


def history(book, chart):
    """Recover causal edges from local succession and bilateral ticket ordinals."""
    pages = {
        int(home): bytes.fromhex(prefix + book["words"][home])
        for home, prefix in book["prior"].items()
    }
    incoming, outgoing = defaultdict(list), defaultdict(list)
    parents = {}
    for home, page in pages.items():
        for index, byte in enumerate(page, 1):
            node = (home, index)
            parents[node] = {(home, index - 1)} if index > 1 else set()
            tag, op = divmod(byte, 8)
            assert op < 6
            peer = chart[str(home)]["doors" if op < 3 else "incoming"][op % 3]
            if peer in pages:
                if op < 3:
                    outgoing[home, peer].append((node, tag))
                else:
                    incoming[peer, home].append((node, tag))
    assert outgoing.keys() == incoming.keys()
    for pair, issues in outgoing.items():
        for (issue, tag), (receipt, seen) in zip(issues, incoming[pair], strict=True):
            assert tag == seen
            parents[receipt].add(issue)
    return parents, pages


def project(parents, marks):
    """Greatest past and least future Y credit, including the event itself."""
    order = list(TopologicalSorter(parents).static_order())
    dates = {node: n for n, node in enumerate(marks, 1)}
    lower, upper = {}, {}
    for node in order:
        past = [lower[p] for p in parents[node] if p in lower]
        if past:
            lower[node] = max(past)
        if node in dates:
            assert node not in lower or lower[node] < dates[node]
            lower[node] = dates[node]
    for node in reversed(order):
        if node in dates:
            assert node not in upper or upper[node] > dates[node]
            upper[node] = dates[node]
        if node in upper:
            for p in parents[node]:
                upper[p] = min(upper.get(p, upper[node]), upper[node])
    return lower, upper


def replay_cuts(parents, marks, assigned):
    """Construct a full allowed event order attaining each proposed readout."""
    augmented = {n: pred.copy() for n, pred in parents.items()}
    for node, count in assigned.items():
        augmented[node].add(marks[count - 1])
        augmented[marks[count]].add(node)
    order = list(TopologicalSorter(augmented).static_order())
    mark_set = set(marks)
    count = 0
    for node in order:
        count += node in mark_set
        if node in assigned:
            assert count == assigned[node]


def arm(chart, study, variant, mark, occupied):
    book = study["runs"][f"{variant}/{mark}"]
    _, tickets, _ = OPTICS["books"](book["prior"], book["words"], chart)
    motors = set(study["drivers"])
    receiver = study["drivers"][-1]
    (fork,) = [q for q in chart[str(receiver)]["doors"] if q % 10**6 == 788051]
    fork_issues = sorted(u for u in tickets if u[0] == fork)
    pilots = {u for u in tickets if u[0] in motors} | set(fork_issues[1:])
    path = OPTICS["ordinary"](15, tickets, pilots)
    assert {u for u, _ in path} | pilots == set(tickets)
    (launch, arrival), (reply, landing) = path[-2:]
    assert launch[0] == 12 and arrival[0] == reply[0] == fork
    assert landing[0] % 10**6 == (788054 if occupied else 788060)

    parents, pages = history(book, chart)
    marks = [(fork, i) for i, byte in enumerate(pages[fork], 1) if byte % 8 >= 3]
    low, high = project(parents, marks)
    assert low[arrival] == high[arrival] and low[reply] == low[landing]
    assert high[launch] == low[arrival]
    # Removing the sole pre-flight fork-to-launch receipt leaves the
    # remote issue without a lower causal date on this clock.
    (prior_link,) = [
        (p, n)
        for n, preds in parents.items()
        if n[0] == launch[0] and n[1] < launch[1]
        for p in preds
        if p[0] == fork
    ]
    control = parents.copy()
    issue, receipt = prior_link
    control[receipt] = parents[receipt] - {issue}
    assert launch not in project(control, marks)[0]

    # A distant event between successive marks k and k+1 has prefix count k.
    # Movable continuous dates within those marks give a wider enclosure.
    y_date = low[arrival]
    if occupied:
        p_date, last = low[launch], high[landing] - 1
        outer_p, outer_last = p_date, last + 1
    else:
        p_date, last = high[launch] - 1, low[landing]
        outer_p, outer_last = p_date + 1, last
    replay_cuts(parents, marks, {launch: p_date, landing: last})
    assert y_date < last and outer_p <= y_date
    return (
        (last - p_date) * (last - y_date),
        (outer_last - outer_p) * (outer_last - y_date),
    )


def ratios(chart, study, variant, mark):
    vacant = arm(chart, study["0"], variant, mark, False)
    occupied = arm(chart, study["1"], variant, mark, True)
    return tuple(Fraction(a, b) for a, b in zip(occupied, vacant, strict=True))


def check():
    read_archive = READER["load"]
    fixed = read_archive(PILOT / "meter.json.gz")
    scans = read_archive(PILOT / "release_phases/books.json.gz")
    assert fixed.keys() == scans.keys() == {"14", "18"}
    sharp = [
        Fraction(x)
        for x in ("16/3", "6", "20/3", "22/3", "8", "25/6", "9", "29/3", "31")
    ]
    outer = [
        Fraction(x)
        for x in ("51/4", "57/4", "63/4", "69/4", "75/4", "13", "21", "45/2", "96")
    ]
    for width, base in fixed.items():
        for variant in ("echo", "withheld"):
            for mark in (14, 15, 16, 17, 18, 22):
                assert ratios(
                    base["roster"], base["trials"]["ring"], variant, mark
                ) == (sharp[0], outer[0])
            scan = scans[width]
            for i, (s, b) in enumerate(zip(sharp, outer, strict=True), 3):
                rings = scan["triggers"][str(i)]["ring"]
                assert ratios(scan["roster"], rings, variant, 22) == (s, b)
        print(
            f"Width {width}: launch 3 ≤16/3 prefix or ≤51/4 continuous; all phases ≤31 or ≤96."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
