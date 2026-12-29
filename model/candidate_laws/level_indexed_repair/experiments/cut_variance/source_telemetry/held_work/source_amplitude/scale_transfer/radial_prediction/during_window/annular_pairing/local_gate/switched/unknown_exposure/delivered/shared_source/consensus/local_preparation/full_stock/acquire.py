"""Gate 2's usual second source grant using its own earlier placement record."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
from itertools import islice, takewhile
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
original = run_path(str(HERE.parent / "acquire.py"))
rig, radial = original["rig"], original["radial"]
take, pay, point, since = (rig[k] for k in ("take", "pay", "point", "since"))
cohort = rig["native"]["cohort"]


def classify(words):
    received = sum((w & 7) >= 3 for w in words)
    if received == 12:
        return "twelve"
    if received == 13:
        return "thirteen"
    assert received == 11 and len(words) > 4
    return "eleven-first" if (words[4] & 7) == 3 else "eleven-other"


def release(bank, interior):
    h = 2
    first = None
    while h in interior:
        side = int(bank.hand[h])
        peer = int(bank.near[h, side])
        credited = int(bank.credit[peer]) + 1
        index = int(bank.credit[peer] + bank.debit[peer])
        serial = int(bank.sent[h, side]) + 1
        pay(bank, array("i", [h]))
        assert int(bank.sent[h, side]) == serial and int(bank.credit[peer]) == credited
        code = int(bank.words(peer)[index]) & 7
        assert code >= 3 and bank.priority[peer, code - 3] == h
        if first is None:
            first = [h, side, serial, peer, credited]
        h = peer
    return first, h


def trial(
    base,
    prior,
    region,
    gates,
    wired,
    early,
    late,
    which,
    arm,
    raw,
    ref,
    bins,
    *,
    classify_local=classify,
    observe_report=None,
):
    active = classify_local(prior) == which
    budget = Counter(
        {h: 3 * (rig["SEAL"] * n + rig["TOTAL"]) for h, n in wired[2].items()}
    )
    budget[43] += 25
    budget.update(early + late + list(rig["callers"]))
    budget.update({h: 5 for h in gates})
    bank = radial["reserve"](base, budget)
    take(bank, {h: 2 for h in gates}, limit=0)
    science = point(bank)
    assert early[:2] == [0, 2] and 2 not in early[2:]
    earned = cohort(bank, region, early[:1])
    version = int(bank.debit[2] + bank.credit[2])
    take(bank, [2], limit=0)
    assert bank.funding_log[2, version][-1] == 1 and bank.stock[2] == 2
    if active:
        ticket, hit = release(bank, region)
        earned[hit] += 1
    earned.update(cohort(bank, region, early[2:]))
    balance = 1 + sum(1 if (int(w) & 7) >= 3 else -1 for w in bank.words(2)[version:])
    assert balance == int(bank.stock[2]) - 1 == int(not active)
    catches = sum(earned.values())
    assert catches == len(early) - int(not active)
    if active:
        assert since(bank, science) == raw["early"]
    take(bank, {h: 3 for h in gates}, limit=0)
    opening = point(bank)
    intervals = {h: (int(science[h]), int(opening[h])) for h in gates}
    report = rig["deliver"](bank, wired, intervals, "before")
    if active:
        assert all(report[k] == ref[k] for k in report)
    words4 = bytes.fromhex(report["words"]["4"])
    channel = 3 + list(bank.priority[4]).index(1)
    work = sum(1 for _ in takewhile(lambda w: (w & 7) == channel, words4))
    code = words4[work] & 7
    assert code >= 3 and bank.priority[4, code - 3] == 15
    prefix = []
    for h, end in (
        (4, int(opening[4]) + work + 1),
        (43, report["receiverVersions"][1]),
    ):
        book = json.dumps(
            list(islice(bank.journal(h), end + 1)),
            sort_keys=True,
            separators=(",", ":"),
        )
        funds = tuple(
            (v, tuple(amts))
            for (site, v), amts in sorted(bank.funding_log.items())
            if site == h and v <= end
        )
        table = bins[h]
        prefix.append(table.setdefault((book, funds), len(table)))
    if observe_report is not None:
        observe_report(bank, report)
    probe = point(bank)
    take(bank, rig["callers"], limit=0)
    for h in rig["callers"]:
        pay(bank, array("i", [h]))
    if active:
        assert since(bank, probe) == raw["probes"]
    else:
        ticket, hit = release(bank, region)
        earned[hit] += 1
    earned.update(cohort(bank, region, late))
    assert sum(earned.values()) == 12
    for h, n in sorted(earned.items()):
        pay(bank, array("i", [h]) * n)
    take(bank, {43: 5}, limit=0)
    paid = 0
    while bank.stock[43] > 1:
        amount = min(3, int(bank.stock[43]) - 1)
        pay(bank, array("i", [43]) * amount)
        paid += amount
    take(bank, {43: 2}, limit=0)
    assert not bank.remaining
    width = report["receiverCredits"][1] - report["receiverCredits"][0]
    limit = {"baseline": 526, "annulus": 527}[arm]
    assert width == limit - int(not active) and paid == width + 23
    mark = original["herald"](rig, bank, width, limit)
    assert mark["sourcesAt4"] == [13] * (1 + int(active)) + [15]
    return dict(
        priorAt2=prior.hex(),
        grantAt2=version,
        extraHeld=balance,
        ticket=ticket,
        earlyCatch=catches,
        lateCatch=12 - catches,
        frame43=report["receiverCredits"],
        paid43=paid,
        work4=work,
        prefixClasses=prefix,
        herald=mark,
    )


def run(
    policies=("twelve", "eleven-other", "eleven-first", "thirteen"),
    classify_local=classify,
):
    cold = radial["Settlement"](
        radial["prepare"](202, seed=1500, stock=4, reverse_priority=True)
    ).advance()
    opening = point(cold)
    refs = json.loads(
        gzip.decompress((original["DELIVERED"] / "reports.json.gz").read_bytes())
    )
    bins = {4: {}, 43: {}}
    books = {}
    for key, sites, cuts, gates, placement, _, raw in rig["cases"]():
        seed, m, arm = key.split("/")
        if seed != "1500" or arm not in ("baseline", "annulus"):
            continue
        base = radial["settle"](
            cold, [a[(int(m) >> i) & 1] for i, a in enumerate(radial["switches"](cold))]
        )
        assert since(base, opening) == placement
        prior = bytes(base.words(2)[opening[2] :])
        early, late = (rig["funding"](raw[k]) for k in ("early", "late"))
        wired = rig["wiring"](sites, gates)
        for gate in policies:
            books[f"{arm}/{m}/{gate}"] = trial(
                base,
                prior,
                cuts[8][0],
                gates,
                wired,
                early,
                late,
                gate,
                arm,
                raw,
                refs[key]["before"],
                bins,
                classify_local=classify_local,
            )
    assert len(books) == 32 * len(policies)
    return books


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    data = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "gate-books.json.gz"
    if args.record:
        archive.write_bytes(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(archive.read_bytes())
    print("Verified 128 funded local-gate runs at source 2.")
