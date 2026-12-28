"""Identify the sources from the two local assay books and delimit the clock claim."""

from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from forward import forecast, initial_hands  # noqa: E402
from separate import calibrate, calibration, packet, verify  # noqa: E402

OBS = (32674310, 32674323)
LINKS = ((32674307,), (32674326, 32674332))


def paid_reports(words, roster, links, debit_clock=True):
    """Take only the chosen senders' arrivals, in the recipient's local order."""
    credit = debit = 0
    out = []
    for k in words:
        if k < 3:
            debit += 1
        else:
            credit += 1
            sender = roster[1][k - 3]
            if sender in links:
                out.append((sender, credit, debit) if debit_clock else (sender, credit))
    return tuple(out)


def identify(labels, views):
    groups = defaultdict(Counter)
    for label, view in zip(labels, views, strict=True):
        groups[view][label] += 1
    return len(groups), sum(max(counts.values()) for counts in groups.values())


def collisions(labels, site_views):
    """Bit (i,j) marks unequal target answers with identical local views."""
    label_masks = defaultdict(int)
    for i, y in enumerate(labels):
        label_masks[y] |= 1 << i
    width = len(labels)
    result = {}
    for site, views in site_views.items():
        view_masks = defaultdict(int)
        for i, view in enumerate(views):
            view_masks[view] |= 1 << i
        mask = 0
        for label, view in zip(labels, views, strict=True):
            mask = (mask << width) | (view_masks[view] & ~label_masks[label])
        result[site] = mask
    return result


def ambiguous_prefixes(labels, records):
    """Positive evidence available if no different answer extends BOTH books."""
    return [
        (i, j)
        for i, pair in enumerate(records)
        for j, other in enumerate(records)
        if labels[i] != labels[j]
        and all(b[: len(a)] == a for a, b in zip(pair, other, strict=True))
    ]


def read_shots(reference, pairs, labels):
    # Build the dictionary from the old calibration, before opening any held records.
    hands = initial_hands(reference)
    old_roster = reference["rosters"][0]
    predicted = []
    decoder = {}
    for pair, label in zip(pairs, labels, strict=True):
        books = forecast(reference, pair, hands)
        visible = tuple(
            paid_reports(books[u], old_roster[str(u)], links)
            for u, links in zip(OBS, LINKS, strict=True)
        )
        assert decoder.setdefault(visible, label) == label
        predicted.append(books)
    later = packet(HERE.parent / "within.json.gz")
    roster = later["rosters"][0]
    assert all(old_roster[k] == roster[k] for k in old_roster.keys() & roster.keys())
    cases = later["shots"]["0/0"]
    assert len(cases) == len(pairs) + 1
    data = {mode: defaultdict(list) for mode in ("fresh", "dated", "history")}
    messages = []
    for pair, label, prediction in zip(pairs, labels, predicted, strict=True):
        case = cases["%d/%d" % pair]
        probe = case["probe"]["books"]
        for k in old_roster:
            assert prediction.get(int(k), b"") == bytes.fromhex(probe.get(k, ""))
        for k in roster:
            u = int(k)
            fresh = bytes.fromhex(probe.get(k, ""))
            pre = tuple(
                bytes.fromhex(s["books"].get(k, ""))
                for s in (*case["stages"], case["task"])
            )
            start = sum(b >= 3 for w in pre for b in w)
            data["fresh"][u].append(fresh)
            data["dated"][u].append((start, fresh))
            data["history"][u].append((*pre, fresh))
        message = []
        for u, links in zip(OBS, LINKS, strict=True):
            row = roster[str(u)]
            local = data["fresh"][u][-1]
            reports = paid_reports(local, row, links)
            # Every used local receipt matches a real issue at the named payer.
            for v in links:
                k = roster[str(v)][0].index(u)
                issues = bytes.fromhex(probe[str(v)]).count(k)
                assert sum(h == v for h, *_ in reports) == issues
            message.append(reports)
        messages.append(tuple(message))
        assert decoder[messages[-1]] == label
    return data, messages, roster


def reversed_control(reference, pairs, labels):
    hands = initial_hands(reference)
    roster = reference["rosters"][1]
    control = packet(HERE / "priority.json.gz")
    collision = defaultdict(list)
    for pair, label in zip(pairs, labels, strict=True):
        forecasted = forecast(reference, pair, hands, reverse=True)
        visible = tuple(
            paid_reports(forecasted[u], roster[str(u)], links)
            for u, links in zip(OBS, LINKS, strict=True)
        )
        collision[visible].append((pair, label))
    [ambiguous] = [
        group for group in collision.values() if len({v for _, v in group}) > 1
    ]
    assert ambiguous == [
        ((32674404, 33360898), (2, 2)),
        ((32674418, 33360898), (0, 2)),
    ]
    measured = []
    raw = []
    for pair, _ in ambiguous:
        case = control["shots"][str(pair[0])]
        stock, last = Counter(reference["parked"]), {}
        assert case["flight"]["grants"] == list(pair)
        assert case["task"]["grants"] == [32670746, 32670739]
        assert case["probe"]["grants"] == reference["sites"]
        for key in ("flight", "task", "probe"):
            verify(case[key], control["roster"], stock, last)
        forecasted = forecast(reference, pair, hands, reverse=True)
        native = case["probe"]["books"]
        for k in roster:
            assert forecasted.get(int(k), b"") == bytes.fromhex(native.get(k, ""))
        words = tuple(bytes.fromhex(native[str(u)]) for u in OBS)
        raw.append(words)
        measured.append(
            tuple(
                paid_reports(w, roster[str(u)], links)
                for u, w, links in zip(OBS, words, LINKS, strict=True)
            )
        )
    assert measured[0] == measured[1]
    assert raw[0][0] != raw[1][0] and raw[0][1] == raw[1][1]
    extra_sender = 32674305
    arrivals = [
        paid_reports(row[0], roster[str(OBS[0])], (extra_sender,)) for row in raw
    ]
    assert [x[5] for x in arrivals] == [(extra_sender, 18, 16), (extra_sender, 18, 15)]
    print("Reversed-priority collision confirmed for", [p for p, _ in ambiguous])
    print(
        "Complete fresh books coincide at each observer:",
        [a == b for a, b in zip(*raw)],
    )


def main():
    ref = packet(HERE.parent / "books.json.gz")
    q, _ = calibrate(ref)
    lead = calibration(ref)
    pairs = sorted(product(*lead))
    labels = [tuple(q.get(u, 0) for u in pair) for pair in pairs]
    data, messages, roster = read_shots(ref, pairs, labels)
    assert len(pairs) == 247 and len(roster) == 186
    for mode, readings in data.items():
        for i in range(2):
            assert all(collisions([y[i] for y in labels], readings).values())
        bad = collisions(labels, readings)
        unique = [
            p for p in combinations(sorted(bad), 2) if not (bad[p[0]] & bad[p[1]])
        ]
        assert unique == [OBS]
        print(mode, "sole pair:", *OBS)
    full = list(zip(*(data["fresh"][u] for u in OBS), strict=True))
    assert identify(labels, full) == (240, 247)
    assert identify(labels, messages) == (233, 247)

    # Every subchoice of one incoming link at each named observer.
    max_one_each = 0
    for links in product(*(roster[str(u)][1] for u in OBS)):
        views = [
            tuple(
                paid_reports(w, roster[str(u)], {v})
                for u, v, w in zip(OBS, links, row, strict=True)
            )
            for row in full
        ]
        max_one_each = max(max_one_each, identify(labels, views)[1])
    assert max_one_each == 245
    # All incoming senders, with ordinal credits but no count of intermediate debits.
    in_only = [tuple(bytes(b for b in w if b >= 3) for w in row) for row in full]
    assert identify(labels, in_only) == (231, 243)
    assert identify(
        labels,
        [tuple(tuple(w.count(k) for k in range(6)) for w in row) for row in full],
    ) == (32, 153)
    for name, records, expected in (
        ("all events", full, 5),
        ("three links", messages, 7),
    ):
        comparable = ambiguous_prefixes(labels, records)
        failures = {i for i, _ in comparable}
        assert len(failures) == expected
        i, j = comparable[0]
        print(
            name, "positive prefixes:", len(labels) - len(failures), "of", len(labels)
        )
        print(
            "  Prefix witness:", pairs[i], labels[i], "extends to", pairs[j], labels[j]
        )
    assert all(
        pre == (b"", b"", fresh)
        for pre, fresh in zip(
            data["history"][OBS[0]], data["fresh"][OBS[0]], strict=True
        )
    )
    assert OBS[0] not in ref["sites"] and OBS[1] in ref["sites"]
    for mode in ("dated", "history"):
        dated = [
            tuple((*data[mode][u][i][:-1], *data["fresh"][u][i]) for u in OBS)
            for i in range(len(labels))
        ]
        assert len({i for i, _ in ambiguous_prefixes(labels, dated)}) == 5
    reversed_control(ref, pairs, labels)
    print("Both labels predicted from three fresh links on all 247 closed queries.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    main()
