"""Acquire and score an interior timing comparison on a physical Level 202 collar."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "outlets/full"))
from run import PAYER, RECEIVER, chart, drain, native_map
from continuation import advance_reserved, reserve
from engine import Settlement

OUTLET = PAYER
APERTURE = RECEIVER


def paths(start, length, unavailable):
    if length == 0:
        yield [start]
        return
    for v in sorted(chart(start)):
        if v in unavailable or drain(v // 2):
            continue
        for tail in paths(v, length - 1, unavailable | {start}):
            yield [start, *tail]


def setup():
    # Select by physical adjacency and cyclic order, independently of all runs.
    for meet in sorted(set(chart(APERTURE)) - {OUTLET}):
        if drain(meet // 2):
            continue
        for switch in sorted(set(chart(meet)) - {APERTURE}):
            if drain(switch // 2):
                continue
            for arc in paths(switch, 5, {APERTURE, OUTLET}):
                if arc[-1] != meet:
                    continue
                start_side = chart(switch).index(meet)
                if chart(switch)[(start_side + 1) % 3] != arc[1]:
                    continue
                used = {APERTURE, OUTLET, *arc}
                for backwards in paths(switch, 3, used):
                    for pilot in paths(APERTURE, 11, used | set(backwards)):
                        return dict(arc=arc, beam=backwards[::-1], pilot=pilot[::-1])
    raise RuntimeError("No local aperture satisfies the enrolled geometry")


def opening(plan, reverse):
    arc, beam, pilot = plan["arc"], plan["beam"], plan["pilot"]
    used = set(arc + beam + pilot + [OUTLET])
    assert len(set(arc)) == 6 and set(arc) & set(beam) == {arc[0]}
    assert set(pilot) & (set(beam) | set(arc)) == set()
    mesh, _ = native_map(used)
    indices = {h: i for i, h in enumerate(mesh.names)}

    def loc(u):
        return 2 * indices[u // 2] + u % 2

    for u in used:
        assert mesh.active[loc(u)]
        for side, v in enumerate(chart(u)):
            dest = mesh.near[loc(u), side]
            assert dest == (mesh.sink if drain(v // 2) else loc(v))
    prepare_path = lambda path: zip(path, path[1:])
    for u, v in [
        *prepare_path(beam),
        *prepare_path(pilot),
        *prepare_path(arc[1:]),
        (arc[0], arc[-1]),
        (arc[-1], APERTURE),
        (APERTURE, OUTLET),
    ]:
        mesh.hand[loc(u)] = chart(u).index(v)
    terminal = next(side for side, v in enumerate(chart(OUTLET)) if drain(v // 2))
    mesh.hand[loc(OUTLET)] = terminal
    mesh.stock[loc(arc[-1])] = mesh.stock[loc(APERTURE)] = 0
    if reverse:
        # The stock whole-sphere outlet helper normally uses descending order.
        mesh.priority.sort(axis=1)
        for i, row in enumerate(mesh.priority):
            mesh.priority[i] = [v for v in row if v >= 0] + [-1] * int((row < 0).sum())
    return mesh, loc


def full_books(bank):
    return {
        str(2 * bank.a.names[i // 2] + i % 2): bank.words(i).tobytes().hex()
        for i in range(bank.a.sink)
        if bank.credit[i] or bank.debit[i]
    }


def acquire(plan, primer, standard, beam_on, reverse):
    mesh, loc = opening(plan, reverse)
    arc, beam, pilot = plan["arc"], plan["beam"], plan["pilot"]
    donor = arc[0] if primer == "switch" else arc[-2]
    launches = ([beam[0]] if beam_on else []) + (
        [pilot[-1 - standard]] if standard else []
    )
    assert all(v % 2 == beam[0] % 2 for v in launches)
    bank = reserve(Settlement(mesh).advance(), [loc(u) for u in [donor, *launches]])
    advance_reserved(bank, [loc(donor)])
    assert bank.settled and bank.stock[loc(arc[-1])] == 1
    assert bank.credit[loc(arc[-1])] == 1 and not bank.debit[loc(arc[-1])]
    prefix = full_books(bank)
    advance_reserved(bank, [loc(u) for u in launches])
    assert bank.settled
    return dict(
        prime=prefix, settled=full_books(bank), collected=int(bank.stock[mesh.sink])
    )


def decode(words, ascending):
    sent, got, terminal, views = {}, {}, set(), {}
    for label, hexword in words.items():
        home = int(label)
        payers = sorted(
            (u for u in chart(home) if not drain(u // 2)), reverse=not ascending
        )
        counts = Counter()
        credit = 0
        view = []
        for entry, byte in enumerate(bytes.fromhex(hexword), 1):
            op, mask = byte % 8, byte // 8
            counts[op] += 1
            if op < 3:
                peer = chart(home)[op]
                key = (home, op, counts[op])
                sent[key] = mask
                if drain(peer // 2):
                    terminal.add(key)
            else:
                credit += 1
                peer = payers[op - 3]
                key = (peer, chart(peer).index(home), counts[op])
                got[key] = mask
            view.append(
                dict(
                    payer=peer if op >= 3 else home,
                    recipient=home if op >= 3 else peer,
                    incoming=op >= 3,
                    ticket=list(key),
                    entry=entry,
                    credit=credit,
                    mask=mask,
                )
            )
        views[home] = view
    assert got == {k: v for k, v in sent.items() if k not in terminal}
    return views, terminal


def score(case, plan, primer, standard, beam_on, ascending):
    first, primeterm = decode(case["prime"], ascending)
    final, terminal = decode(case["settled"], ascending)
    arc, approach, pilot = plan["arc"], plan["beam"], plan["pilot"]
    meet = arc[-1]
    before = arc[0] if primer == "switch" else arc[-2]
    assert set(first) == {meet, before} and not primeterm
    assert [r["payer"] for r in first[meet]] == [before]
    later = {h: records[len(first.get(h, [])) :] for h, records in final.items()}
    if beam_on:
        beam = approach + (arc[1:] if primer == "switch" else [meet]) + [APERTURE]
    else:
        beam = []
    std = pilot[-standard - 1 :] if standard else []
    expected = Counter((u, v) for path in (beam, std) for u, v in zip(path, path[1:]))
    if std and beam:
        expected[APERTURE, OUTLET] += 1
        expected[OUTLET, next(v for v in chart(OUTLET) if drain(v // 2))] += 1
    actual = Counter(
        (row["payer"], row["recipient"])
        for records in later.values()
        for row in records
        if not row["incoming"]
    )
    assert actual == expected
    assert len(terminal) == case["collected"] == int(bool(std and beam))
    arrivals = [r for r in later.get(APERTURE, []) if r["incoming"]]
    forecast = sorted((len(p) - 1, p[-2]) for p in (beam, std) if p)
    assert [r["payer"] for r in arrivals] == [u for _, u in forecast]
    assert [r["credit"] for r in arrivals] == list(range(1, len(arrivals) + 1))
    if beam:
        # Every scientific link up to this aperture is unique and disjoint from
        # the independent pilot, even where the two records have zero tags.
        for i, u in enumerate(beam[1:-1], 1):
            assert [(r["payer"], r["recipient"]) for r in later[u]] == [
                (beam[i - 1], u),
                (u, beam[i + 1]),
            ]
    return dict(
        primingTicket=first[meet][0],
        beamTransfers=max(0, len(beam) - 1),
        apertureReceipts=arrivals,
        terminalBook=final.get(OUTLET, []),
    )


def run(acquiring, write):
    plan = setup()
    archive = HERE / "books.json.gz"
    if acquiring:
        cases = {}
        for order in (0, 1):
            for primer in ("switch", "other"):
                for standard in (0, 3, 7, 11):
                    for beam_on in (0, 1):
                        key = f"{order}/{primer}/{standard}/{beam_on}"
                        cases[key] = acquire(
                            plan, primer, standard, beam_on, bool(order)
                        )
        data = json.dumps(cases, separators=(",", ":"), sort_keys=True).encode()
        if write:
            archive.write_bytes(gzip.compress(data, mtime=0))
        assert data == gzip.decompress(archive.read_bytes())
    cases = json.loads(gzip.decompress(archive.read_bytes()))
    readings = {}
    for key, case in cases.items():
        order, primer, standard, on = key.split("/")
        readings[key] = score(
            case, plan, primer, int(standard), int(on), bool(int(order))
        )
    for order in (0, 1):
        for pilot in (3, 7, 11):
            short = readings[f"{order}/other/{pilot}/1"]
            long = readings[f"{order}/switch/{pilot}/1"]
            assert short["terminalBook"] == long["terminalBook"]
            assert [r["credit"] for r in short["terminalBook"]] == [1, 1]
            assert short["beamTransfers"] == 5 and long["beamTransfers"] == 9

            def beam_ticket(row):
                return next(
                    r["ticket"]
                    for r in row["apertureReceipts"]
                    if r["payer"] == plan["arc"][-1]
                )

            assert beam_ticket(short) == beam_ticket(long)
    focus = {
        k: r for k, r in readings.items() if k.startswith("0/") and k.endswith("/1")
    }
    report = dict(geometry=plan, settings=len(readings), representative=focus)
    text = json.dumps(report, indent=2) + "\n"
    if write:
        (HERE / "readings.json").write_text(text)
    assert text == (HERE / "readings.json").read_text()
    print("Verified", len(readings), "preparations", plan)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--acquire", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    run(args.acquire or args.write, args.write)
