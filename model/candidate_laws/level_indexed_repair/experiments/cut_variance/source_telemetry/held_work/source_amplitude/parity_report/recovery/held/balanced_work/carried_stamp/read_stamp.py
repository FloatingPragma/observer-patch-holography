"""Find the best next-door transfer in the old books, then check both new receipts."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read_work import (  # noqa: E402
    after_source,
    book,
    classes,
    incidence,
    join,
    load,
    reconstruct_marks,
)


def slope(values):
    """Largest absolute slope of an event on this observed partition."""
    bins = Counter()
    for m, value in enumerate(values):
        bins[value] += (-1) ** m.bit_count()
    return Fraction(sum(max(0, a) for a in bins.values()), 16)


def candidates(sites, stamps, prefixes):
    found = []
    for h, info in sorted(sites.items()):
        v = info["near"][info["hand"]]
        if v not in sites or h in (0, 5) or v in (0, 5):
            continue
        for k in (0, 1):
            old = [s[v][k] for s in stamps]
            if len(set(old)) != 1:
                continue
            incoming = [s[h][k] for s in stamps]
            result = [max(a, b) for a, b in zip(old, incoming, strict=True)]
            if slope(incoming):
                found.append((h, v, k, incoming, old, result))
    source_homes = {0, 3, 2, 9, 4, 13, 6, 1}
    recoverable = 0
    for h, v, _, _, _, result in found:
        if slope(result) == 0:
            continue
        assert not source_homes.intersection((h, v))
        joint = classes([(words.get(h, b""), words.get(v, b"")) for words in prefixes])
        recoverable += all(len({result[m] for m in group}) == 1 for group in joint)
    best = max(slope(c[5]) for c in found)
    positive = next(c for c in found if slope(c[5]) == best)
    control = next(c for c in found if c[2:4] == positive[2:4] and not slope(c[5]))
    return (
        positive,
        control,
        dict(
            recoverableFromBothHistories=recoverable,
            spreads=sum(slope(c[5]) != 0 for c in found),
            clipped=sum(slope(c[5]) == 0 for c in found),
            bestPossible=str(slope([tuple(x) for x in stamps])),
            largestRaw=str(max(slope(c[3]) for c in found)),
            largestRetained=str(best),
        ),
    )


def read():
    held = load(HERE.parents[1] / "books.json.gz")
    previous = load(HERE.parent / "books.json.gz")
    shots = json.loads((HERE / "shots.json").read_text())
    sites = {int(h): v for h, v in held["sites"].items()}
    stamps = []
    prefixes = []
    terminal = None
    for m in range(16):
        first = book(held["modes"]["location"]["runs"][str(m)]["words"])
        combined = join(first, book(previous[str(m)]["second"]))
        prefixes.append(combined)
        stamps.append(reconstruct_marks(sites, previous["initialStamps"], combined)[0])
        state = after_source(sites, combined)
        if terminal is None:
            terminal = state
        assert terminal == state
    positive, control, search = candidates(terminal, stamps, prefixes)
    assert (
        search["bestPossible"]
        == search["largestRaw"]
        == search["largestRetained"]
        == "1/16"
    )
    assert search["recoverableFromBothHistories"] == 0
    assert positive[:3] == (35, 56, 1) and control[:3] == (54, 33, 1)
    examples = {}
    for h, v, k, carried, prior, retained in (positive, control):
        assert [m for m, x in enumerate(carried) if x == 1906] == [14]
        assert set(carried) == {1906, 1907}
        local_classes = classes(
            [(prefix.get(h, b""), prefix.get(v, b"")) for prefix in prefixes]
        )
        if h == 35:
            assert local_classes == [list(range(16))]
        else:
            assert local_classes == [list(range(0, 16, 2)), list(range(1, 16, 2))]
        description = None
        for m in range(16):
            r = shots[str(m)][str(h)]
            assert r["senderBefore"] == list(stamps[m][h])
            assert r["receiverBefore"] == list(stamps[m][v])
            expected = [
                max(a, b) for a, b in zip(stamps[m][h], stamps[m][v], strict=True)
            ]
            assert expected == r["receiverAfter"] and expected[k] == retained[m]
            events, _, _, sends, hits, _, _ = incidence(terminal, book(r["words"]))
            assert len(events) == 2 and len(sends) == 1 and sends.keys() == hits.keys()
            ticket = next(iter(sends))
            send, recv = events[sends[ticket]], events[hits[ticket]]
            a, b = r["journals"]
            assert (send[0], recv[0]) == (h, v)
            assert send[1] == a["version"] and recv[1] == b["version"]
            assert send[2] == a["clock"]["credit"] and recv[2] == b["clock"]["credit"]
            assert a["owner"] == b["peer"] and b["owner"] == a["peer"]
            assert a["contact"] == b["contact"] == [a["owner"], *ticket[1:]]
            assert send[5] == recv[5] == a["packetLabels"] == b["packetLabels"]
            assert a["grantsSincePrevious"] == [1] and "grantsSincePrevious" not in b
            assert "latestForeignCredit" not in a and "latestForeignCredit" not in b
            marker = dict(
                ticket=ticket,
                payer=h,
                receiver=v,
                payerCredit=send[2],
                receiverCredit=recv[2],
                packetLabels=send[5],
            )
            if description is None:
                description = marker
            assert description == marker
            assert r["journals"] == shots["0"][str(h)]["journals"]
        examples[str(h)] = dict(
            **description,
            earlierReceiver=prior[0],
            carriedAt14=carried[14],
            carriedElsewhere=carried[0],
            retainedAt14=retained[14],
            retainedElsewhere=retained[0],
            localPrintedSlope="0",
            twoHomeHistoricalWordClasses=local_classes,
        )
    return dict(search=search, trials=examples, lessFrequentPlacement=14)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    flags = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    data = json.dumps(read(), indent=2) + "\n"
    dest = HERE / "readings.json"
    if flags.record:
        dest.write_text(data)
    assert data == dest.read_text()
    print(
        "Source-book selection, intermediate copied marks and fresh bilateral entries verified."
    )
