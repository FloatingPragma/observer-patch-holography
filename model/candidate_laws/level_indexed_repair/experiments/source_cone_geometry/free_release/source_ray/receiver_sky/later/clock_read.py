"""Independently pair every science and clock ticket and check one flat timing account."""

from collections import Counter, defaultdict
from fractions import Fraction
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
M = R["RAY"]["M"]
ARMS = R["ARMS"]


def books(prior, fresh, chart):
    sides = [{}, {}]
    events = {}
    preceding = {}
    for home, raw in fresh.items():
        h = int(home)
        previous = bytes.fromhex(prior[home])
        counts = Counter()
        for ver, word in enumerate(previous + bytes.fromhex(raw), 1):
            mask, op = divmod(word, 8)
            inbound = op >= 3
            peer = chart[home]["incoming" if inbound else "doors"][op % 3]
            assert peer is not None
            p, q = (peer, h) if inbound else (h, peer)
            counts[p, q] += 1
            if ver <= len(previous):
                continue
            node = (h, ver)
            sides[inbound][p, q, counts[p, q]] = node
            events[node] = word
            preceding[node] = {(h, ver - 1)} if ver > len(previous) + 1 else set()
    assert sides[0].keys() == sides[1].keys()
    tickets = {}
    for key, paid in sides[0].items():
        heard = sides[1][key]
        assert events[paid] // 8 == events[heard] // 8
        preceding[heard].add(paid)
        tickets[paid] = heard
    return events, tickets, preceding


def ordinary(e, tickets, retired):
    """Recover a sole paid flight from the earliest unretired issue at its current home."""
    outs = defaultdict(list)
    for p, q in tickets.items():
        if p not in retired:
            outs[p[0]].append((p, q))
    for group in outs.values():
        group.sort(reverse=True)
    paid = []
    h = e
    while outs[h]:
        p, q = outs[h].pop()
        paid.append((p, q))
        h = q[0]
    assert not any(outs.values())
    return paid


def compatible(material, marks, preceding):
    """Assign times to all observer records respecting strict local and bilateral order."""
    fixed = {node: Fraction(i) for i, node in enumerate(marks, 1)}
    wait = Fraction(1, 16)
    for i, (issue, arrival) in enumerate(material):
        fixed[issue] = Fraction(13, 4) + Fraction(i, 2)
        fixed[arrival] = fixed[issue] + Fraction(1, 2) - wait
    order = tuple(TopologicalSorter(preceding).static_order())
    # A gap between the selected rational anchors can contain the entire finite DAG.
    epsilon = Fraction(1, 16 * (len(order) + 1))
    dates = {}
    for node in order:
        minimum = max(
            (dates[p] + epsilon for p in preceding[node]), default=Fraction(-100)
        )
        dates[node] = fixed.get(node, minimum)
        assert dates[node] >= minimum
    return dates


def check_gate(panel, width, arm, r):
    row = panel["trials"][arm]
    chart = panel["roster"]
    cut = row["continuation"][r]
    e, v = cut["emitter"], cut["receiver"]
    src = panel["sources"]
    assert not {e, v} & set(src)
    expected_source = "C3" == arm
    near = int(r) <= 5
    expected_peer = (
        (788043 if near else 788132)
        if expected_source
        else (788157 if near else 788146)
    )
    steps = (11 if near else 23) if expected_source else 5
    paths = []
    for name, shot in cut["settings"].items():
        tag, dose = map(int, name.split("/"))
        assert shot["prior"][str(e)] == shot["prior"][str(v)] == ""
        assert shot["closing_bids"] == cut["bids"] == row["opening_bids"]
        assert [len(z) - 1 for z in cut["bids"]] == [2, 2 if arm == "blank" else 1]
        events, tickets, _ = books(shot["prior"], shot["science"], chart)
        science = ordinary(e, tickets, {})
        assert not set(src) & set(int(s) for s in shot["science"])
        if not dose:
            assert not science
            continue
        assert len(science) == steps
        assert science[-1][0][0] % 1000000 == expected_peer and science[-1][1] == (v, 1)
        for issue, credit in science:
            assert events[issue] // 8 & 24 == events[credit] // 8 & 24 == tag
        paths.append([q[0] for p, q in science])
    assert paths[0] == paths[1] == paths[2]
    return [e, *paths[0]]


def check_clock(data, gates, arm, r, mode, dose):
    chart = data["roster"]
    source = data["sources"]
    row = data["trials"][arm]["continuation"][r]
    e, rhome, A, D = (row[k] for k in ("emitter", "receiver", "relay", "remote"))
    s = row["cases"][f"{mode}/{dose}"]
    bench = gates["trials"][arm]["continuation"][r]
    startbids = bench["bids"]
    assert s["end_bids"] == startbids
    events, tickets, preceding = books(s["prior"], s["words"], chart)
    retire = {}
    for p, q, i, j in s["retired"]:
        assert tickets[p, i] == (q, j) and (p, i) not in retire
        assert mode != "bare" and p in ({A} if mode == "direct" else {D, A})
        retire[p, i] = (q, j)
    counts = Counter((p[0], q[0]) for p, q in retire.items())
    if mode != "bare":
        for home in [A] if mode == "direct" else [A, D]:
            assert [counts[home, x] for x in chart[str(home)]["doors"]] == [
                s["turns"]
            ] * 3
    marks = sorted(q for p, q in retire.items() if p[0] == A and q[0] == e)
    assert len(marks) == s["turns"] and not set(source) & set(
        int(h) for h in s["words"]
    )
    science = ordinary(e, tickets, retire)
    path = [e] + [q[0] for p, q in science]
    assert path == s["science_path"]
    if dose == 0:
        assert (
            not science
            and not s["heard"]
            and not s["returned"]
            and s["reply_bids"] is None
        )
        return
    assert s["reply_bids"] == startbids and s["heard"] and s["returned"]
    trace = R["RAY"]["path"](e, bench["settings"]["8/1"]["science"], gates["roster"])
    expected = trace + [e]
    assert path[: len(expected)] == expected
    cutoff = len(trace)
    original = science[:cutoff]
    recv = original[-2][1]
    reply = original[-1][0]
    assert recv[0] == reply[0] == rhome
    assert reply[1] == recv[1] + 1
    assert all(events[p] // 8 & 8 for p, q in original)
    assert (
        all(not events[p] // 8 & 16 for p, q in original[:-1])
        and events[reply] // 8 & 16
    )
    issue = original[0][0]
    returned = original[-1][1]
    lo = sum(j < issue for j in marks)
    hi = sum(j < returned for j in marks)
    ticks = sum(q[0] == e for p, q in original)
    assert ticks == (3 if arm == "C3" else 1)
    if mode == "relayed":
        assert (lo, hi) == (3, (9 if r == "5" else 15) if arm == "C3" else 6)
        assert any(j > returned for j in marks)
        compatible(science, marks, preceding)
    elif mode == "direct":
        assert (lo, hi) == (3, 30 if arm == "C3" else 6)
    return lo, hi, len(original), ticks


def main():
    gates = M["load"](HERE / "gates.json.gz")
    clocks = M["load"](HERE / "echo.json.gz")
    for archive in (gates, clocks):
        assert archive["14"]["trials"] == archive["18"]["trials"]
    for w in ("14", "18"):
        for arm in ARMS:
            for r in ("4", "5", "7", "8"):
                check_gate(gates[w], w, arm, r)
            for r in ("5", "8"):
                for mode in ("bare", "direct", "relayed"):
                    for dose in (0, 1):
                        rec = check_clock(clocks[w], gates[w], arm, r, mode, dose)
                        if w == "14" and rec:
                            print(
                                arm,
                                r,
                                mode,
                                "marks before issue and return, contacts, emitter science credits",
                                rec,
                            )
    print(
        "All receipts pair bilaterally. All six relayed source/disk combinations admit a single fixed science transit and wait in local tick units."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    main()
