"""Read the held 13-to-51 contrast from cold clocks and paired tickets, without the simulator."""

from argparse import ArgumentParser
from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SIX = HERE.parent
sys.path.insert(0, str(SIX))
from read_modes import (  # noqa: E402
    GATES,
    RING,
    after_source,
    book,
    dsq,
    incidence,
    load,
    measure,
    mul,
    response_modes,
)

sys.path.insert(0, str(SIX.parent / "free_return"))
from source_records import source_archive  # noqa: E402


def trained_projectors():
    """Fit once using only the six earlier gate launches on 1501, placement 0."""
    training = source_archive(1501)
    cold = {int(h): s for h, s in training["sites"].items()}
    sites = after_source(
        cold, book(training["modes"]["location"]["runs"]["0"]["words"])
    )
    raw = load(SIX / "books.json.gz")["1501/0"]
    matrix = []
    for h, g in zip(RING, GATES, strict=True):
        counts, flow, _ = measure(sites, raw[f"gate/{g}"])
        assert sum(counts) == flow[g, h] == 40
        matrix.append([Q(n, 40) for n in counts])
    return response_modes(matrix)


def verify_cold(raw, archived):
    histories = book(raw)
    assert set(histories) == set(RING + GATES)
    for h, words in histories.items():
        s = archived[h]
        ops = [b & 7 for b in words]
        assert all(op < 6 for op in ops)
        doors = [op for op in ops if op < 3]
        assert [doors.count(i) for i in range(3)] == s["sent"]
        assert len(doors) == s["debit"] and len(ops) - len(doors) == s["credit"]
        assert all(op == (s["hand"] + i - len(doors)) % 3 for i, op in enumerate(doors))
        # Every cold message on a link between these twelve homes has both
        # endorsements, in the same directed order, including its payload.
        for side, peer in enumerate(s["near"]):
            if peer in histories:
                slot = 3 + archived[peer]["priority"].index(h)
                issues = [w >> 3 for w in words if w & 7 == side]
                receipts = [w >> 3 for w in histories[peer] if w & 7 == slot]
                assert issues == receipts


def read_paths(sites, raw, dose, shutter=None):
    """Read every dated hop of each sequentially forwarded payment to first catch."""
    words = book(raw)
    after_source(sites, words)  # Every issue follows the enrolled local door cycle.
    rows, _, _, issues, receipts, _, _ = incidence(sites, words)
    assert issues.keys() == receipts.keys()
    local = defaultdict(deque)
    for n, row in enumerate(rows):
        local[row[0]].append(n)
    landings = []
    witnesses = []
    for shot in range(1, dose + 1):
        h = 13
        path = [h]
        while True:
            sent = rows[local[h].popleft()]
            t = sent[4]
            assert sent[3] < 3
            if h == 13 and len(path) == 1:
                launch = sent
            h = sites[h]["near"][sent[3]]
            receipt = local[h].popleft()
            assert receipt == receipts[t]
            path.append(h)
            if h in GATES or h == shutter:
                break
        landings.append(h)
        if h == 51:
            witnesses.append(
                dict(
                    launch=shot,
                    path=path,
                    firstTicket=launch[4],
                    creditAt13=launch[2],
                    lastTicket=t,
                    creditAtLastPayer=sent[2],
                    creditAt51=rows[receipt][2],
                )
            )
    assert not any(local.values())
    return landings, witnesses


def ranges(landings, modes):
    counts = [landings.count(g) for g in GATES]
    dose = len(landings)
    held = dose - sum(counts)
    summary = dict(counts=counts, heldAt30=held)
    if held:
        # In the shutter control some grants never reach a terminal. The enrolled
        # six-outcome distribution has no reading on that altered experiment.
        return summary
    launch = [Q(n, dose) for n in counts]
    terminal = [Q(g == 51) for g in GATES]
    d = {}
    for gain in (Q(1, 2), Q(1, 4), Q(1, 5)):
        left, right = mul([launch, terminal], modes[gain])
        d[str(gain)] = dsq(left, right)
    d["full"] = dsq(launch, terminal)
    assert sum(d[str(q)] for q in (Q(1, 2), Q(1, 4), Q(1, 5))) == d["full"]
    summary["squared"] = {k: str(v) for k, v in d.items()}
    return summary


def check():
    modes = trained_projectors()
    collection = load(HERE / "held-books.json.gz")
    assert set(collection) == {"1499", "1500"}
    out = dict(terminals=GATES, training="1501/0", openings={})
    for seed in (1499, 1500):
        opening = collection[str(seed)]
        archived = source_archive(seed)
        cold = {int(h): s for h, s in archived["sites"].items()}
        verify_cold(opening["coldWords"], cold)
        assert set(opening["arms"]) == set(map(str, range(16)))
        summary = {}
        groups = {name: Counter() for name in ("short", "held", "firstAt51")}
        for mask in range(16):
            src = book(archived["modes"]["location"]["runs"][str(mask)]["words"])
            incidence(cold, src)
            sites = after_source(cold, src)
            for h in RING + GATES:
                grant = sum(
                    pair[(mask >> i) & 1] == h
                    for i, pair in enumerate(archived["sourcePairs"])
                )
                changes = (
                    sites[h]["debit"]
                    - cold[h]["debit"]
                    - (sites[h]["credit"] - cold[h]["credit"])
                )
                assert changes == grant
            arm = opening["arms"][str(mask)]
            assert set(arm) == {"open40", "open8", "hold30"}
            ends, witnesses = read_paths(sites, arm["open40"], 40)
            early, early_hits = read_paths(sites, arm["open8"], 8)
            shutter, shutter_hits = read_paths(sites, arm["hold30"], 40, shutter=30)
            assert early == ends[:8] and early_hits == [
                w for w in witnesses if w["launch"] <= 8
            ]
            for h, prefix in book(arm["open8"]).items():
                assert book(arm["open40"])[h].startswith(prefix)
            assert witnesses and not shutter_hits and 30 in shutter
            complete, short, held = (ranges(v, modes) for v in (ends, early, shutter))
            assert complete["squared"]["1/2"] == "3/4"
            groups["short"][short["squared"]["1/2"]] += 1
            groups["held"][held["heldAt30"]] += 1
            groups["firstAt51"][witnesses[0]["launch"]] += 1
            summary[mask] = dict(
                open40=complete, open8=short, hold30=held, firstAt51=witnesses[0]
            )
        assert any(q != "3/4" for q in groups["short"])
        out["openings"][str(seed)] = dict(groups=groups, placements=summary)
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(check(), indent=2) + "\n"
    dest = HERE / "held-readings.json"
    if opts.record:
        dest.write_text(raw)
    assert dest.read_text() == raw
    print(
        "All 32 held 40-launch comparisons, their short prefixes and shutters replayed."
    )
