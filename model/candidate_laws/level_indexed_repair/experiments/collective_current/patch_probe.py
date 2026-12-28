"""Choose two sites on the archived patch flight, then release a fresh unit at each."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path[:0] = [str(LAW / "observer_trials"), str(LAW)]
from continuation import advance_reserved, reserve
from engine import Settlement, prepare
from reacquire import books, snapshot

FLIGHT = HERE.parent / "flight_detection/books.json.gz"
TURN = HERE.parent / "matter_clock/turn-books.json.gz"
MARK = (72, 2, 581)


def archived_sites():
    archived = json.loads(gzip.decompress(FLIGHT.read_bytes()))
    decode = runpy.run_path(str(FLIGHT.with_name("check.py")))["decode"]
    reference, joint = [
        archived["arms"][name] for name in ("original-shut", "reference-shut")
    ]
    base, baseline_issues, *_ = decode(reference, archived["sink"])
    both, joint_issues, _, paths, _, stops = decode(joint, archived["sink"])
    assert not stops and len(joint_issues) - len(baseline_issues) == 1554
    assert set(baseline_issues) <= set(joint_issues)
    excess = Counter(ticket[0] for ticket in set(joint_issues) - set(baseline_issues))
    funded = Counter(ticket[0] for ticket in paths["reference"])
    offered = []
    for u in sorted(excess):
        if u in (49, 72) or not excess[u]:
            continue
        old = [e for e in base.get(u, ()) if e["op"] < 3]
        new = [e for e in both[u] if e["op"] < 3]
        first_extra = next(e for e in new if e["ticket"] not in baseline_issues)
        side = first_extra["op"]
        if old:
            assert (old[-1]["op"] + 1) % 3 == side
        predicted = (side + excess[u]) % 3
        neighbours = joint["local"][str(u)]["near"]
        if archived["sink"] in (neighbours[side], neighbours[predicted]):
            continue
        offered.append(
            dict(
                site=u,
                excessIssues=excess[u],
                addedUnitIssues=funded[u],
                baselineNextSide=side,
                currentPredictedSide=predicted,
                fundingOnlyPredictedSide=(side + funded[u]) % 3,
                lastBaselinePaid=old[-1]["ticket"] if old else None,
                firstExcessPaid=first_extra["ticket"],
                lastJointPaid=new[-1]["ticket"],
            )
        )
    # Select on the reference and exposed archives before any assay. At a full
    # turn prefer a disagreeing funded-body count, and at a partial turn prefer
    # a home where the added physical unit never paid. Then minimize dose and ID.
    full = min(
        (r for r in offered if r["excessIssues"] % 3 == 0),
        key=lambda r: (r["addedUnitIssues"] % 3 == 0, r["excessIssues"], r["site"]),
    )
    partial = min(
        (r for r in offered if r["excessIssues"] % 3 != 0),
        key=lambda r: (
            r["addedUnitIssues"] != 0,
            r["currentPredictedSide"] == r["fundingOnlyPredictedSide"],
            r["excessIssues"],
            r["site"],
        ),
    )
    return archived, [full, partial]


def common_cut(archived):
    mesh = prepare(202, placement=1, seed=1499, stock=4, reverse_priority=True)
    cold = Settlement(mesh).advance()
    assert cold.fingerprint() == archived["cold"]
    shell = [int(v) for u in (0, 2) for v in mesh.near[u]]
    cut = reserve(cold, shell + [0] * 15)
    del cold
    advance_reserved(cut, shell)
    for _ in range(14):
        advance_reserved(cut, [0])
    assert cut.settled
    previous = snapshot(cut)
    advance_reserved(cut, [0], limit=1)
    while cut.sent[MARK[:2]] < MARK[2]:
        assert not cut.settled
        advance_reserved(cut, limit=1)
    historical = json.loads(gzip.decompress(TURN.read_bytes()))
    assert books(cut, previous) == historical["prefix"]
    assert np.count_nonzero(cut.stock[mesh.active] > 1) == 1 and cut.stock[49] == 2
    return cut


def read_grant(parent, site):
    trial = reserve(parent, [site])
    advance_reserved(trial, [site])
    assert trial.settled
    start = int(parent.credit[site] + parent.debit[site])
    side = int(trial.words(site)[start]) & 7
    assert side < 3
    payee = int(parent.near[site, side])
    assert payee != parent.a.sink
    other_start = int(parent.credit[payee] + parent.debit[payee])
    first = next(e for e in trial.journal(site) if e["version"] == start + 1)
    second = next(e for e in trial.journal(payee) if e["version"] == other_start + 1)
    assert first["kind"] == "debit" and second["kind"] == "credit"
    assert (
        first["contact"] == second["contact"]
        and first["packetLabels"] == second["packetLabels"]
    )
    ordinal = int(np.count_nonzero((parent.words(site) & 7) == side)) + 1
    assert first["contact"][2] == ordinal
    assert first["clock"]["credit"] == int(parent.credit[site])
    assert second["clock"]["credit"] == int(parent.credit[payee]) + 1
    return dict(
        site=site,
        side=side,
        payee=payee,
        ordinal=ordinal,
        credit=first["clock"]["credit"],
        issue=first,
        receipt=second,
    )


def measure():
    archived, enrolled = archived_sites()
    frozen = [
        (r["site"], r["baselineNextSide"], r["currentPredictedSide"]) for r in enrolled
    ]
    assert frozen == [(99, 1, 1), (68, 2, 0)]
    print("Ticket-only enrollment and door forecasts", frozen, flush=True)
    cut = common_cut(archived)
    mark = snapshot(cut)
    for name, extra, arm, forecast in (
        ("baseline", [], "original-shut", "baselineNextSide"),
        ("exposed", [72], "reference-shut", "currentPredictedSide"),
    ):
        bank = reserve(cut, extra)
        advance_reserved(bank, extra)
        assert bank.settled and np.all(bank.stock[bank.a.active] == 1)
        assert books(bank, mark) == archived["arms"][arm]["local"]
        for r in enrolled:
            visit = read_grant(bank, r["site"])
            assert visit["side"] == r[forecast] and visit["receipt"] is not None
            r[name] = visit
            print(
                name,
                visit["site"],
                visit["side"],
                visit["payee"],
                visit["ordinal"],
                flush=True,
            )
        del bank
    for r in enrolled:
        a, b = r["baseline"], r["exposed"]
        assert (b["side"] - a["side"]) % 3 == r["excessIssues"] % 3
        assert b["credit"] - a["credit"] == r["excessIssues"]
        if not r["excessIssues"] % 3:
            assert b["ordinal"] - a["ordinal"] == r["excessIssues"] // 3
    return dict(
        seed=1499,
        trigger=MARK,
        archivedFlightSHA256=sha256(FLIGHT.read_bytes()).hexdigest(),
        closedPreparationsVerified=["original-shut", "reference-shut"],
        probes=enrolled,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    out = json.dumps(measure(), indent=2) + "\n"
    path = HERE / "patch-probes.json"
    if args.record:
        path.write_text(out)
    assert path.read_text() == out
