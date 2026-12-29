"""Use 0's prior local receipts to choose when its funded source unit is released."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
from itertools import islice, takewhile
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DELIVERED = HERE.parents[2]
rig = run_path(str(DELIVERED / "acquire.py"))
radial = rig["radial"]
native = rig["native"]
take, pay, point, since = (rig[k] for k in ("take", "pay", "point", "since"))
herald = run_path(str(HERE / "herald.py"))["send"]
HOMES = (4, 43)
POLICIES = {"all": (4, 7), "four": (4,), "seven": (7,), "none": ()}


def held_flight(bank, interior):
    """Walk the already funded reserve until it reaches the original catcher."""
    h = 0
    ticket = None
    while h in interior:
        side = int(bank.hand[h])
        peer = int(bank.near[h, side])
        src_credit, dst_credit = int(bank.credit[h]), int(bank.credit[peer])
        version = int(bank.debit[peer] + bank.credit[peer])
        ordinal = int(bank.sent[h, side]) + 1
        pay(bank, array("i", [h]))
        assert (
            int(bank.sent[h, side]) == ordinal
            and int(bank.credit[peer]) == dst_credit + 1
        )
        incoming = int(bank.words(peer)[version])
        assert bank.priority[peer, (incoming & 7) - 3] == h and (incoming & 7) >= 3
        if ticket is None:
            ticket = [h, side, ordinal, src_credit, peer, dst_credit + 1]
        h = peer
    return ticket, h


def trial(
    base,
    cut0,
    cold_credit,
    region,
    gates,
    early,
    late,
    wired,
    policy,
    reference,
    raw,
    symbols,
    reference_count,
    *,
    admit=None,
    observe_report=None,
):
    budget = Counter(
        {h: 3 * (rig["SEAL"] * n + rig["TOTAL"]) for h, n in wired[2].items()}
    )
    budget[43] += 25
    budget.update(early + late + list(rig["callers"]))
    budget.update({h: 5 for h in gates})
    bank = radial["reserve"](base, budget)
    local = bytes(bank.words(0)[cut0:])
    heard = sum((w & 7) >= 3 for w in local)
    assert heard == int(bank.credit[0]) - cold_credit and heard in (4, 7)
    # At this point the controller has observed only 0's completed placement.
    if admit is None:
        immediate = heard in POLICIES[policy]
    else:
        sixth = next(islice(bank.journal(0), cut0 + 6, None))
        immediate = admit(policy, local, sixth)
    take(bank, {h: 2 for h in gates}, limit=0)
    origin = point(bank)
    assert early[0] == 0 and 0 not in early[1:] + late
    take(bank, [0], limit=0)
    assert bank.funding_log[0, int(origin[0])][-1] == 1
    assert bank.stock[0] == 2
    earned = Counter()
    if immediate:
        first, catcher = held_flight(bank, region)
        earned[catcher] += 1
    earned.update(native["cohort"](bank, region, early[1:]))
    early_at_zero = bytes(bank.words(0)[int(origin[0]) :])
    science_early = since(bank, origin)
    balance = 1 + sum(1 if (w & 7) >= 3 else -1 for w in early_at_zero)
    assert balance == int(bank.stock[0]) - 1 == int(not immediate)
    receipts_early = sum(earned.values())
    assert receipts_early == len(early) - int(not immediate)
    if immediate:
        assert science_early == raw["early"]
    take(bank, {h: 3 for h in gates}, limit=0)
    opening = point(bank)
    intervals = {h: (int(origin[h]), int(opening[h])) for h in gates}
    report = rig["deliver"](bank, wired, intervals, "before")
    if immediate:
        assert all(reference[k] == v for k, v in report.items())
    stop43 = report["receiverVersions"][1]
    root = bytes.fromhex(report["words"]["43"])
    block = bytes.fromhex(report["words"]["4"])
    payment = 3 + list(bank.priority[4]).index(1)
    work = len(list(takewhile(lambda w: (w & 7) == payment, block)))
    # Stop 4's count on the actual following local event, independently of 43.
    assert work < len(block)
    closing = block[work] & 7
    assert closing >= 3 and bank.priority[4, closing - 3] == 15
    end4 = int(opening[4]) + work + 1
    saved = []
    for h, end in ((4, end4), (43, stop43)):
        entries = json.dumps(
            list(islice(bank.journal(h), end + 1)),
            sort_keys=True,
            separators=(",", ":"),
        )
        funds = tuple(
            (v, tuple(amounts))
            for (s, v), amounts in sorted(bank.funding_log.items())
            if s == h and v <= end
        )
        bucket = symbols[h]
        saved.append(bucket.setdefault((entries, funds), len(bucket)))
    if observe_report is not None:
        observe_report(bank, report)
    before = point(bank)
    take(bank, rig["callers"], limit=0)
    for h in rig["callers"]:
        pay(bank, array("i", [h]))
    if immediate:
        assert since(bank, before) == raw["probes"]
    if not immediate:
        # No further grant is made at 0 to release its retained unit.
        first, catcher = held_flight(bank, region)
        earned[catcher] += 1
    earned.update(native["cohort"](bank, region, late))
    assert sum(earned.values()) == rig["TOTAL"]
    for h, n in sorted(earned.items()):
        pay(bank, array("i", [h]) * n)
    # Compare the original task redemption, leaving all reported science grants accounted.
    take(bank, {43: 5}, limit=0)
    paid = 0
    while bank.stock[43] > 1:
        n = min(3, int(bank.stock[43]) - 1)
        pay(bank, array("i", [43]) * n)
        paid += n
    take(bank, {43: 2}, limit=0)
    assert not bank.remaining
    if immediate:
        assert paid == reference["work"]["paid"]
    window = report["receiverCredits"][1] - report["receiverCredits"][0]
    assert reference_count == rig["SEAL"] * len(gates) + len(early)
    message = herald(rig, bank, window, reference_count)
    assert len(message["sourcesAt4"]) - 1 == 1 + int(immediate)
    if base.credit[0] == cold_credit + 4 and policy == "all":
        control = herald(rig, bank, window, reference_count, broken=True)
        assert control["sourcesAt4"] == [15]
    else:
        control = None
    return dict(
        herald=message,
        interruptedHerald=control,
        priorLocalWord=local.hex(),
        priorCredit=int(base.credit[0]),
        gateChangedAtVersion=int(origin[0]),
        immediate=immediate,
        earlyPayable=balance,
        earlyAt0=early_at_zero.hex(),
        earlyCatch=receipts_early,
        lateCatch=12 - receipts_early,
        releaseTicket=first,
        sourceCatcher=catcher,
        at4=work,
        at43=root.hex(),
        frame=report["receiverCredits"],
        paid=paid,
        prefixClasses=saved,
        **({"sixthForeignCredit": sixth.get("latestForeignCredit")} if admit is not None else {}),
    )


def run(policies=POLICIES, admit=None):
    archive = json.loads(gzip.decompress((DELIVERED / "reports.json.gz").read_bytes()))
    cold = radial["Settlement"](
        radial["prepare"](202, seed=1500, stock=4, reverse_priority=True)
    ).advance()
    opening = point(cold)
    symbols = {h: {} for h in HOMES}
    results = {}
    for key, sites, cuts, gates, previous, _, raw in rig["cases"]():
        seed, placement, arm = key.split("/")
        if seed != "1500" or arm not in ("baseline", "annulus"):
            continue
        mask = int(placement)
        base = radial["settle"](
            cold,
            [pair[(mask >> i) & 1] for i, pair in enumerate(radial["switches"](cold))],
        )
        assert since(base, opening) == previous
        wired = rig["wiring"](sites, gates)
        early, late = (rig["funding"](raw[k]) for k in ("early", "late"))
        for policy in policies:
            results[f"{arm}/{mask}/{policy}"] = trial(
                base,
                int(opening[0]),
                int(cold.credit[0]),
                cuts[8][0],
                gates,
                early,
                late,
                wired,
                policy,
                archive[key]["before"],
                raw,
                symbols,
                {"baseline": 526, "annulus": 527}[arm],
                admit=admit,
            )
    assert len(results) == 32 * len(policies)
    return results


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    data = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "gate-books.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(target.read_bytes())
    print(
        "Verified 32 preparations, four actual gate programmes and all 1,536 source arrivals."
    )
