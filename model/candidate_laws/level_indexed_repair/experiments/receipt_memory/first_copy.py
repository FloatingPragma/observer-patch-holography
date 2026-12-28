"""Retrospective check from Ada and Bea's two local contact tapes."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from engine import PAIRS, Settlement, prepare  # noqa: E402

PAIR = [0, 4]
TARGET = sum(1 << k for k in PAIR)


def require(ok, label):
    if not ok:
        raise ValueError(label)


def local(rows):
    # Keep the opening, contact, side ordinal and packet. Do not read page,
    # offer, acknowledgement or first-seen fields to predict the comparison.
    owner = rows[0]["owner"]
    mask = rows[0]["labels"]
    book = []
    seal = None
    j = 0
    for i, e in enumerate(rows[1:], 1):
        old = mask
        if e["kind"] == "credit":
            j += 1
            mask |= e["packetLabels"]
        require(j == e["clock"]["credit"], "Clock mismatch")
        event = dict(
            owner=owner,
            version=i,
            credit=j,
            kind=e["kind"],
            peer=e["peer"],
            contact=e["contact"],
            before=old,
            packet=e["packetLabels"],
            after=mask,
        )
        book.append(event)
        if old != mask and mask == TARGET:
            require(seal is None, "Duplicate authorship")
            seal = event
    return book, seal


def after(book, start, receiver):
    return next(
        e
        for e in book
        if e["version"] > start["version"]
        and e["kind"] == "debit"
        and e["peer"] == receiver
    )


def match(sent, book):
    (got,) = (
        e for e in book if e["kind"] == "credit" and e["contact"] == sent["contact"]
    )
    require(got["packet"] == sent["packet"], "Two different packets")
    return got


def read(a, b):
    ada, left = local(a)
    bea, right = local(b)
    if left is None and right is None:
        return None
    require(left is not None and right is not None, "Missing local author")
    sent = after(ada, left, right["owner"])
    received = match(sent, bea)
    echo = after(bea, received, left["owner"])
    confirmed = match(echo, ada)
    require(right["version"] <= received["version"], "Bea's original came later")
    return dict(
        adaSeal=left,
        beaSeal=right,
        offer=sent,
        delivery=received,
        echo=echo,
        confirmation=confirmed,
    )


def run(level, mute):
    a = prepare(level, stock=4, seed=1477, placement=1, mute_fifth=mute)
    x = Settlement(a).advance()
    require(x.settled, "Incomplete")
    ada, bea = (list(x.journal(h)) for h in (0, a.bea))
    predicted = read(ada, bea)
    # Open the implementation's page indexes and contact annotations only now.
    checks = [w for e in ada for w in e.get("acknowledged", []) if w["sources"] == PAIR]
    k = PAIRS.index(tuple(PAIR))
    for h, entries, name in [(0, ada, "adaSeal"), (a.bea, bea, "beaSeal")]:
        if mute:
            require(
                predicted is None and not checks and not x.page[h, k], "Mute control"
            )
            continue
        seal = predicted[name]
        expect = dict(sources=PAIR, writer=a.address(h), writerCredit=seal["credit"])
        require(entries[seal["version"]]["original"] == expect, "Local seal")
        require(x.page[h, k] == (seal["credit"] << 32) + h + 1, "First entry")
    if not mute:
        require(
            checks
            == [
                dict(
                    sources=PAIR,
                    writer=a.address(0),
                    writerCredit=predicted["adaSeal"]["credit"],
                    AdaAcknowledgementCredit=predicted["confirmation"]["credit"],
                )
            ],
            "Returned offer",
        )
        require(
            x.page[0, k] == x.offer[k] != x.page[a.bea, k], "Different first entries"
        )
    return dict(
        level=level,
        mute=bool(mute),
        paid=int(x.sent.sum()),
        history=x.fingerprint(),
        comparison=predicted,
        checkedAgainst=checks,
    ), [
        [(e["kind"], e["contact"], e["clock"]) for e in entries[1:]]
        for entries in (ada, bea)
    ]


def census():
    results = []
    for level in (1, 202):
        full, f = run(level, False)
        mute, m = run(level, True)
        require(m == f, "Traffic changed with mute")
        results.extend([full, mute])
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    path = HERE / "first_copy.json"
    args = parser.parse_args()
    result = census()
    text = json.dumps(result, indent=2) + "\n"
    if args.verify:
        require(path.read_text() == text, "Receipt drift")
    else:
        path.write_text(text)
    for row in result:
        print(row["level"], row["mute"], row["checkedAgainst"])
