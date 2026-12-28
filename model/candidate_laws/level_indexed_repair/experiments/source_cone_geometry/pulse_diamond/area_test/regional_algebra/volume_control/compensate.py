"""Test a volume-cancelling direction on a common dated interval of four records."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from check import closure, width  # noqa:E402
from read import CUT, MATERIAL, after_source, book, incidence, interval, load  # noqa:E402

SETTINGS = (6, 7, 15, 14)
ANCHOR = (34, 1, 645)
ALL = (2, 3, 6, 7, 10, 11, 14, 15)
CLOSE = (45, 0, 646)


def exposure(state, words):
    events, tickets, index, paid, got, actions, joined = incidence(state, words)
    assert joined[2]
    assert sorted(t for t in paid if t[:2] == (45, 0))[8] == CLOSE
    opening = [events[paid[ANCHOR]][:3], events[got[ANCHOR]][:3]]
    closing = [events[paid[CLOSE]][:3], events[got[CLOSE]][:3]]
    assert opening == [(34, 3865, 1931), (57, 3854, 1926)]
    assert closing == [(45, 3873, 1935), (66, 3934, 1966)]
    keys = sorted(tickets[i] for i in interval(index[ANCHOR], index[CLOSE], joined))
    _, after = closure([index[k] for k in keys], joined)
    paired = defaultdict(list)
    for k in keys:
        for n in (paid[k], got[k]):
            home, entry, credit, op, ticket, payload = events[n]
            paired[home].append((entry, credit, op, ticket, payload))
    # As a sensitivity check, keep separate issue and receipt events from the
    # issue of the opening ticket to the receipt of the closing ticket.
    distinct = interval(paid[ANCHOR], got[CLOSE], actions)
    tagged = {(events[n][4], events[n][3] >= 3) for n in distinct}
    assert len(distinct) == len(tagged)
    return (
        dict(
            start=opening,
            end=closing,
            count=len(keys),
            relationCount=sum(v.bit_count() - 1 for v in after),
            **width(keys, after),
            separateActionCount=len(distinct),
        ),
        set(keys),
        {h: tuple(sorted(row)) for h, row in paired.items()},
        tagged,
    )


def differences(pairs):
    return [
        dict(
            start=i,
            end=j,
            added=sorted(pairs[j] - pairs[i]),
            lost=sorted(pairs[i] - pairs[j]),
        )
        for i, j in ((6, 7), (15, 14))
    ]


def common_readers(books, excluded, settings=SETTINGS):
    homes = sorted(set().union(*books.values()) - excluded)

    def question(h):
        return tuple(books[m].get(h, ()) for m in settings)

    readers = [h for h in homes if len(set(question(h))) == len(settings)]
    pairs = [
        p
        for p in combinations(homes, 2)
        if len(set(zip(*(question(h) for h in p)))) == len(settings)
    ]
    simplest = [(h,) for h in readers] + pairs
    two = next(
        ((a, b) for a in simplest for b in simplest if set(a).isdisjoint(b)), None
    )
    assert two
    return dict(
        solo=readers,
        sufficientPairs=len(pairs),
        twoDisjointGroups=two,
        selectedEntries={h: question(h) for p in two for h in p},
    )


def balance(w):
    # Positive coefficients move mass from 6 to 7 and 15 to 14.
    # The transfer from 2 to 3 can have either sign.
    delta = {
        2: 2 * w - 1,
        3: 1 - 2 * w,
        6: -w,
        7: w,
        10: Q(0),
        11: Q(0),
        14: 1 - w,
        15: w - 1,
    }
    prior = {m: Q(3 if (m & 13).bit_count() % 2 == 0 else 1, 16) for m in ALL}
    assert sum(delta.values()) == 0 and sum(prior.values()) == 1
    assert all(prior[m] >= abs(delta[m]) / 16 for m in ALL)
    assert all(sum(delta[m] for m in ALL if m & bit) == 0 for bit in (1, 2, 4, 8))
    # The first and third switches are simultaneously set only on 7 and 15.
    assert delta[7] + delta[15] == 2 * w - 1
    assert delta[11] + delta[15] == w - 1
    assert (2 * w - 1, w - 1) != (0, 0)
    return {m: str(d) for m, d in delta.items()}


def run():
    archive = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): s for h, s in archive["sites"].items()}
    probe = load(MATERIAL / "paired-1501.json.gz")
    summary, members, local, actions = {}, {}, {}, {}
    for m in ALL:
        source = book(archive["modes"]["location"]["runs"][str(m)]["words"])
        choices = []
        for pair in archive["sourcePairs"]:
            net = [
                sum(1 if w & 7 < 3 else -1 for w in source.get(h, b"")) for h in pair
            ]
            assert sorted(net) == [0, 1]
            choices.append(net[1])
        assert sum(b << i for i, b in enumerate(choices)) == m
        summary[m], members[m], local[m], actions[m] = exposure(
            after_source(sites, source), book(probe[str(m)]["11+10"])
        )
        summary[m]["fundingChoices"] = choices
    assert members[6] < members[7] and members[14] < members[15]
    assert [summary[m]["count"] for m in SETTINGS] == [286, 290, 290, 287]
    assert all(row["width"] == 4 for row in (summary[m] for m in SETTINGS))
    plus = members[7] - members[6]
    minus = members[15] - members[14]
    assert minus < plus and plus - minus == {(111, 1, 642)}
    # The direction transfers alpha from 6 to 7 and 1-alpha from 15 to 14.
    alpha = Q(len(minus), len(plus) + len(minus))
    assert alpha == Q(3, 7)

    def response(key):
        return alpha * (summary[7][key] - summary[6][key]) + (1 - alpha) * (
            summary[14][key] - summary[15][key]
        )

    assert response("count") == response("width") == 0
    excepted = {26, 144} | {h for pair in archive["sourcePairs"] for h in pair}
    people = common_readers(local, excepted)
    assert (
        local[2] == local[3] and members[2] == members[3] and actions[2] == actions[3]
    )
    assert len({tuple(sorted(b.items())) for b in local.values()}) == 7
    groups = ((7, 53, 578), (8, 11, 111))
    for group in groups:
        assert set(group).isdisjoint(excepted)
        assert len({tuple(local[m].get(h, ()) for h in group) for m in ALL}) == 7
    assert members[10] < members[11] and plus < members[11] - members[10]
    assert actions[6] < actions[7] and actions[14] < actions[15]
    assert [len(actions[7] - actions[6]), len(actions[15] - actions[14])] == [9, 7]
    assert len({summary[m]["relationCount"] for m in ALL}) == 7
    assert response("relationCount") == Q(43, 7)
    assert not people["solo"] and people["sufficientPairs"] == 36
    # With uniform unit volume and normalized entropy slope 1, unit
    # area on U plus an exceptional price on e is a passing control.
    au = Q(len(minus))
    ae = (1 + (1 - 2 * alpha) * au) / alpha
    assert alpha * (au + ae) - (1 - alpha) * au == 1 and ae > 2
    for w in (Q(0), Q(1), Q(1, 2)):
        balance(w)
    return dict(
        settings=SETTINGS,
        extendedSupport=ALL,
        mergedPair=[2, 3],
        sevenClassGroups=groups,
        directionForEqualTicketVolumes=balance(alpha),
        exceptionalPriceInLog3Units=str(ae),
        additionalTickets10to11=sorted((members[11] - members[10]) - plus),
        results=summary,
        transfers=differences(members),
        separateActionTransfers=differences(actions),
        readers=people,
        uniformTicketCoefficient=str(alpha),
        meanOrderChange=str(response("relationCount")),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("enable assertions")
    text = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    p = HERE / "records.json"
    if args.record:
        p.write_text(text)
    assert p.read_text() == text
