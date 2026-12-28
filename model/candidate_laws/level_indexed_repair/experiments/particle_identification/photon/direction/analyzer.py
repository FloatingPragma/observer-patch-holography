"""Rotate an untouched downstream gate; then compare equal-budget active announcements."""

import argparse
from hashlib import sha256
import json

from run import HERE, Settlement, instrument, pages, through_collection
from continuation import advance_reserved, reserve


def prepare_cut(seed, sign, side, tags, peer):
    mesh, perm = instrument(seed, sign, "far", tags)
    mesh.hand[0] = side
    mesh.bea = int(perm[peer])
    bank = Settlement(mesh)
    while not bank.credit[0]:
        assert not bank.settled
        bank.advance(limit=1)
        if bank.credit[perm[2]] == 1 and bank.debit[perm[2]] == 0:
            outlet_versions = (bank.credit + bank.debit).copy()
    assert bank.credit[0] == 1 and bank.debit[0] == 0 and bank.stock[0] == 2
    assert int(bank.words(0)[0]) >> 3 == 7 and mesh.address(0) == mesh.address(perm[4])
    identity = sha256(
        bank.stock.tobytes() + bank.hand.tobytes() + bytes((int(bank.progress[0]) % 2,))
    ).hexdigest()
    first_pair = [p[:2] for p in pages(bank, perm, 4)]
    return bank, perm, first_pair, identity, outlet_versions


def rotate(seed, sign, side):
    bank, perm, first_pair, identity, outlet_versions = prepare_cut(
        seed, sign, side, "forward", 13
    )
    while not bank.debit[0]:
        bank.advance(limit=1)
    issue = list(bank.journal(0))[-1]
    assert issue["kind"] == "debit" and issue["clock"]["credit"] == 1
    selected = int(perm[bank.near[0, issue["contact"][1]]])
    assert selected == [13, 15, 1][side]
    route = through_collection(bank, perm, outlet_versions, first_pair[0])
    return dict(
        firstPair=first_pair,
        mechanicsAt4=identity,
        firstIssue=issue,
        firstPayee=selected,
        totalIssuedThroughEachSide=bank.sent[0].tolist(),
        continuation=route,
    )


def announce(seed, sign, switch, tags):
    bank, perm, read_pair, identity, _ = prepare_cut(seed, sign, 0, tags, 15)
    source = [0, 2] in read_pair
    early = {"normal": source, "inverse": not source, "early": True, "late": False}[
        switch
    ]
    funded = reserve(bank, [0])
    if early:
        advance_reserved(funded, [0], limit=0)
    while funded.credit[0] < 2:
        assert not funded.settled
        advance_reserved(funded, limit=1)
    second = next(
        e
        for e in funded.journal(0)
        if e["kind"] == "credit" and e["clock"]["credit"] == 2
    )
    if not early:
        assert second["peer"] == bank.a.address(int(perm[13]))
        advance_reserved(funded, [0], limit=0)
    recipient = int(perm[15])
    while not funded.credit[recipient]:
        assert not funded.settled
        advance_reserved(funded, limit=1)
    receipt = next(e for e in funded.journal(recipient) if e["kind"] == "credit")
    stamp = receipt["latestForeignCredit"]
    assert receipt["clock"]["credit"] == 1 and receipt["packetLabels"] == 7
    assert receipt["contact"] == [funded.a.address(0), 1, 1]
    assert stamp == (1 if early else 2)
    assert sum(sum(x) for x in funded.funding_log.values()) == 1
    grant = [
        [int(perm[u]), int(v), list(values)]
        for (u, v), values in funded.funding_log.items()
    ]
    return dict(
        firstPair=read_pair,
        mechanicsAt4=identity,
        referenceAdmission=grant,
        early=early,
        receipt15=receipt,
        reportedCreditOf4=stamp,
    )


def experiment():
    data = {}
    for seed in (1499, 1501):
        rotary = {}
        for side in range(3):
            arms = [rotate(seed, sign, side) for sign in (1, -1)]
            for key in (
                "mechanicsAt4",
                "firstIssue",
                "firstPayee",
                "totalIssuedThroughEachSide",
                "continuation",
            ):
                assert arms[0][key] == arms[1][key]
            assert arms[0]["firstPair"] != arms[1]["firstPair"]
            rotary[side] = arms
        active = {}
        for tags, switch in (
            ("forward", "normal"),
            ("forward", "inverse"),
            ("forward", "early"),
            ("forward", "late"),
            ("together", "normal"),
        ):
            arms = [announce(seed, sign, switch, tags) for sign in (1, -1)]
            assert arms[0]["mechanicsAt4"] == arms[1]["mechanicsAt4"]
            active[f"{tags}-{switch}"] = arms
        data[seed] = dict(rotary=rotary, announcement=active)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = experiment()
    raw = json.dumps(data, indent=2) + "\n"
    dest = HERE / "analyzer.json"
    if args.record:
        dest.write_text(raw)
    else:
        assert dest.read_text() == raw
    for seed, runs in data.items():
        print(seed, [x[0]["firstPayee"] for x in runs["rotary"].values()])
        print(
            {
                k: [a["reportedCreditOf4"] for a in arms]
                for k, arms in runs["announcement"].items()
            }
        )
