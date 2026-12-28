"""Reconstruct matched regional surveys from the eight source and probe journals."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from compensate import ALL, ANCHOR, CLOSE  # noqa: E402
from read import CUT, MATERIAL, after_source, book, incidence, interval, load  # noqa: E402

PULSE = (45, 0, 645)
PAIRS = ((2, 3), (6, 7), (10, 11), (14, 15))


def local_books(entries):
    books = defaultdict(list)
    for home, entry, credit, operation, ticket, payload in entries:
        books[home].append((entry, credit, operation, ticket, payload))
    return {home: sorted(entries) for home, entries in books.items()}


def spans(books):
    """Absolute first and last entry and local receipt count on both entries."""
    return {h: (b[0][:2], b[-1][:2]) for h, b in books.items()}


def fingerprint(items):
    return sha256(
        json.dumps(items, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def survey(archive, anchor):
    events, tickets, index, issued, received, actions, identified = archive
    assert identified[2] and actions[2]
    pulses = sorted(t for t in issued if t[:2] == (45, 0))
    assert pulses[7:9] == [PULSE, CLOSE]
    members = sorted(
        tickets[i] for i in interval(index[anchor], index[CLOSE], identified)
    )
    paired = local_books(events[n] for t in members for n in (issued[t], received[t]))
    included = [events[n] for n in interval(issued[anchor], received[CLOSE], actions)]
    separate = local_books(included)
    action_ids = sorted(
        (r[4], "issue" if r[3] < 3 else "receipt", r[0]) for r in included
    )
    assert len(action_ids) == len(set(action_ids))
    return {
        "dates": [
            events[n][:3] for t in (anchor, CLOSE) for n in (issued[t], received[t])
        ],
        "ticketIDs": members,
        "actionIDs": action_ids,
        "ticketSpans": spans(paired),
        "actionSpans": spans(separate),
        "ticketBooks": paired,
        "actionBooks": separate,
    }


def changes(a, b):
    return sorted(h for h in set(a) | set(b) if a.get(h) != b.get(h))


def compare(x, y):
    out = {"datesAgree": x["dates"] == y["dates"]}
    for key in ("ticketIDs", "actionIDs"):
        a, b = set(x[key]), set(y[key])
        out[key] = dict(
            counts=[len(a), len(b)], onlyFirst=sorted(a - b), onlySecond=sorted(b - a)
        )
    for key in ("ticketSpans", "actionSpans", "ticketBooks", "actionBooks"):
        a, b = x[key], y[key]
        out[key] = dict(homes=[len(a), len(b)], changedHomes=changes(a, b))
    for key in ("ticketBooks", "actionBooks"):

        def at_entry(records):
            return {r[0]: r for r in records}

        witnesses = []
        for h in changes(x[key], y[key]):
            a, b = (at_entry(z[key].get(h, [])) for z in (x, y))
            first = changes(a, b)[0]
            witnesses.append(
                dict(home=h, entry=first, first=a.get(first), second=b.get(first))
            )
        out[key]["firstDifferencePerHome"] = witnesses
    return out


def classes(arms, keys):
    groups = []
    for m in ALL:
        for grp in groups:
            if all(arms[m][k] == arms[grp[0]][k] for k in keys):
                grp.append(m)
                break
        else:
            groups.append([m])
    return groups


def run():
    source = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): s for h, s in source["sites"].items()}
    probe = load(MATERIAL / "paired-1501.json.gz")
    sources = {}
    arms, control = {}, {}
    for m in ALL:
        words = book(source["modes"]["location"]["runs"][str(m)]["words"])
        bits = []
        for pair in source["sourcePairs"]:
            nets = [
                sum(1 if w & 7 < 3 else -1 for w in words.get(h, b"")) for h in pair
            ]
            assert sorted(nets) == [0, 1]
            bits.append(nets[1])
        assert sum(chosen << i for i, chosen in enumerate(bits)) == m
        sources[m] = bits
        data = incidence(after_source(sites, words), book(probe[str(m)]["11+10"]))
        arms[m] = survey(data, PULSE)
        control[m] = survey(data, ANCHOR)
    surveys = ("dates", "ticketIDs", "actionIDs", "ticketSpans", "actionSpans")
    matched = {}
    for m, n in PAIRS:
        compared = compare(arms[m], arms[n])
        assert all(arms[m][k] == arms[n][k] for k in surveys)
        assert (arms[m]["ticketBooks"] == arms[n]["ticketBooks"]) == (m == 2)
        assert (arms[m]["actionBooks"] == arms[n]["actionBooks"]) == (m == 2)
        matched[f"{m}/{n}"] = compared
    control_pair = compare(control[7], control[15])
    assert control_pair["datesAgree"]
    assert control_pair["ticketIDs"]["counts"] == [290, 290]
    assert (
        len(control_pair["ticketIDs"]["onlyFirst"])
        == len(control_pair["ticketIDs"]["onlySecond"])
        == 3
    )
    assert control_pair["actionIDs"]["counts"] == [573, 574]
    assert (
        control_pair["ticketSpans"]["changedHomes"]
        and control_pair["actionSpans"]["changedHomes"]
    )

    def count_partition(keys):
        result = defaultdict(list)
        for m, arm in control.items():
            result[tuple(len(arm[k]) for k in keys)].append(m)
        return list(result.values())

    combined = count_partition(("ticketIDs", "actionIDs"))
    assert combined == [[2, 3], [6], [7], [10], [11], [14], [15]]
    assert classes(arms, surveys) == [list(p) for p in PAIRS]
    assert (
        classes(arms, ("ticketBooks",)) == classes(arms, ("actionBooks",)) == combined
    )
    return dict(
        sourcePairs=source["sourcePairs"],
        sourceSettings=sources,
        pulseStart=PULSE,
        pulseEnd=CLOSE,
        pairs=matched,
        surveyClasses=classes(arms, surveys),
        bookClasses=combined,
        summaries={
            m: dict(
                ends=arm["dates"], digests={k: fingerprint(v) for k, v in arm.items()}
            )
            for m, arm in arms.items()
        },
        controlStart=ANCHOR,
        control7vs15=control_pair,
        controlMembershipCounts={
            m: [len(v["ticketIDs"]), len(v["actionIDs"])] for m, v in control.items()
        },
        controlTicketCountClasses=count_partition(("ticketIDs",)),
        controlBothCountClasses=combined,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    result = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    path = HERE / "records.json"
    if args.record:
        path.write_text(result)
    assert result == path.read_text()
