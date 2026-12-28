"""Replay the phase-gated survey and check its finite indistinguishability certificate."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
for parent in HERE.parents:
    if (parent / "service.c").is_file() and (parent / "continuation.py").is_file():
        LAW = parent
        break
    candidate = parent / "reverse-engineering-reality/model/candidate_laws/level_indexed_repair"
    if (candidate / "continuation.py").is_file():
        LAW = candidate
        break
else:
    raise RuntimeError("Place beside the Level Indexed Repair v0.1 candidate")
sys.path.insert(0, str(LAW))
from continuation import reserve, advance_reserved
from engine import Settlement, prepare


def suffix(root, bank, h):
    offset = int(root.credit[h] + root.debit[h])
    return bank.words(h)[offset:].tobytes()


def digest(block):
    return hashlib.sha256(block).hexdigest()


def flags_at_cut(bank):
    names = ("stock", "hand", "mask", "page", "known", "offer", "ack", "direct", "first",
             "progress", "sent", "credit", "debit")
    flags = {name: getattr(bank, name).copy() for name in names}
    flags["front"] = tuple(bank.front[j, :bank.credit[h]].copy() for j,h in enumerate((0,bank.a.bea)))
    return flags


def check_cut(x, y, shell):
    differential = {}
    for key in x:
        if key == "front":
            assert all(np.array_equal(a,b) for a,b in zip(x[key],y[key],strict=True))
            continue
        delta = y[key] - x[key]
        if not np.any(delta):
            continue
        values = {int(h): delta[h].tolist() for h in np.flatnonzero(
            (delta != 0).reshape(len(delta), -1).any(axis=1))}
        differential[key] = values
    assert differential == {"sent":{2:[1,1,1]},"debit":{2:3},"credit":{h:1 for h in shell}}
    return differential


def changed_sites(left, right):
    return [h for h in left if left[h] != right[h]]


def first_difference(x, y, opening_clock):
    credits = opening_clock
    for index,(a,b) in enumerate(zip(x,y,strict=False), 1):
        if a != b:
            return {"localSuffixEntry":index, "creditBefore":credits,
                    "shellOpcode":a%8, "centreOpcode":b%8}
        credits += int(a%8 >=3)
    return {"commonPrefix": min(len(x),len(y)), "lengths":[len(x),len(y)]} if x!=y else None


def run(root, first, second, setting, monitor, reverse=False):
    a = root.a
    hubs = (0,2)
    source = []
    for h,centre in zip(hubs,(first,second),strict=True):
        source += [h]*3 if centre else a.near[h].tolist()
    source += [8]
    instrument = 48 if setting == "remote-first" else 9
    bank = reserve(root, source + [instrument])
    advance_reserved(bank, source, limit=1, reverse=reverse)
    cut = flags_at_cut(bank)
    after_cut_credit = old_credit = int(bank.credit[instrument])
    while not bank.settled:
        advance_reserved(bank, limit=1, reverse=reverse)
        new_credit = int(bank.credit[instrument])
        new_marks = range(old_credit+1, new_credit+1)
        eligible = [j for j in new_marks if setting in ("first", "remote-first") or j%2 == int(setting=="odd")]
        if eligible:
            release = {"observedCredit":eligible[0], "creditAtRelease":new_credit,
                       "sinceCut":eligible[0]-after_cut_credit}
            break
        old_credit = new_credit
    else:
        raise AssertionError(f"No qualifying receipt at {instrument} on {setting}")
    advance_reserved(bank, [instrument], reverse=reverse)
    assert bank.settled and bank.stock[-1] == root.stock[-1] + 8
    assert np.array_equal(bank.stock[:-1], root.stock[:-1])
    # At 9 the comparison cut has a local equivalent: its first outgoing paid
    # contact. At 48 its opening already suffices. No global time arms the dial.
    before_first_issue = int(root.credit[instrument])
    if instrument == 9:
        for w in suffix(root,bank,instrument):
            if w % 8 < 3:
                break
            before_first_issue += 1
        else:
            raise AssertionError("No arming issue")
    assert before_first_issue == after_cut_credit
    result = {h:suffix(root,bank,h) for h in monitor}
    centre_word = suffix(root,bank,2)
    assert (centre_word[0] % 8 < 3) == bool(second)
    reports = {"rootsOwnFirstOpcode": centre_word[0]%8, "emitter":instrument,
               "emitterOpeningCredit":int(root.credit[instrument]),"emitterCreditAtCut":after_cut_credit,
               "release":release,
               "receiver18OpeningCredit":int(root.credit[18]),
               "receiver18TerminalReporterMarks":bank.known[18].tolist(),
               "receiver18TerminalCredit":int(bank.credit[18]),
               "receiver18Opcodes":[w%8 for w in result[18]],
               "outsideBooksSHA256":digest(b"".join(len(v).to_bytes(4,"big")+v for v in result.values())),
               "outsideEntries":int(sum(map(len, result.values())))}
    return cut, result, reports


def verify(priority, cross_sweep):
    a = prepare(202,seed=1499,placement=1,stock=4,reverse_priority=priority)
    root = Settlement(a).advance()
    working = list(map(int,np.flatnonzero(a.active)))
    assert root.settled and root.progress[0]%2 == 0
    assert (root.mask[working] == 31).all() and (root.stock[working] == 1).all()
    shell = set(map(int,a.near[2]))
    private = {0,2,*map(int,a.near[0]),*shell}
    outside = sorted(set(working)-private)
    cuts = {}
    summaries = {}
    comparisons = {}
    for first in (0,1):
        books = {}
        cuts = {}
        for second in (0,1):
            for setting in ("first","even","odd","remote-first"):
                cut, books[second,setting], summary = run(root,first,second,setting,outside)
                cuts[second] = cut
                summaries[f"{first}{second}/{setting}"] = summary
        cuts_delta = check_cut(cuts[0], cuts[1], shell)
        for setting in ("first","even","odd","remote-first"):
            x,y = books[0,setting],books[1,setting]
            sites = changed_sites(x,y)
            if setting in ("first","remote-first"):
                assert not sites
            else:
                other = "odd" if setting=="even" else "even"
                assert not changed_sites(x,books[1,other])
                assert not changed_sites(y,books[0,other])
            w = 18 if 18 in sites else (min(sites) if sites else None)
            comparisons[f"{first}/{setting}"] = {
                "outsideDifferent":len(sites), "firstChangedHome":min(sites) if sites else None,
                "receiver18FirstDifference":first_difference(x[18],y[18],int(root.credit[18])),
                "witness":None if w is None else {"home":w, "openingCredit":int(root.credit[w]),
                     "neighbors":a.near[w].tolist(),"incomingPriority":a.priority[w].tolist(),
                     "firstDifference":first_difference(x[w],y[w],int(root.credit[w]))}}
        if cross_sweep:
            for second in (0,1):
                _, reversed_books, _ = run(root,first,second,"even",outside,reverse=True)
                assert reversed_books == books[second,"even"]
    # Decode both bits from two native readings at station 18 on each enrolled phase arm.
    for setting in ("even","odd"):
        for first in (0,1):
            for second in (0,1):
                observed = summaries[f"{first}{second}/{setting}"]
                contacts = observed["receiver18Opcodes"]
                credits = [int(a.priority[18,k-3]) for k in contacts if k >= 3]
                assert credits[1] == (35 if (second == 1) == (setting == "even") else 9)
                assert observed["receiver18TerminalCredit"] == 1926
                assert observed["receiver18TerminalReporterMarks"] == [1919,1898+first]
    return {"root":root.fingerprint(),"priorityReversed":priority,"activeWorkingHomes":len(working),
            "outsideHomes":len(outside),"shell":sorted(shell),"firstServiceDeltaAtFixedOtherSource":cuts_delta,
            "measurements":summaries,"comparisons":comparisons}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record",action="store_true")
    options=parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    result = {"original":verify(True,True), "receiverOrderControl":verify(False,False)}
    out = json.dumps(result,sort_keys=True,indent=2)+"\n"
    p = HERE/"readings.json"
    if options.record:
        p.write_text(out)
    else:
        assert p.read_text()==out
    for label,observations in result.items():
        print(label, {k:v["outsideDifferent"] for k,v in observations["comparisons"].items()})
