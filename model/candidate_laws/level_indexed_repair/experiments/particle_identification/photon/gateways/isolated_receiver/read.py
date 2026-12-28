"""Pair the two clocks and science tickets; score the complete local records."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "energy" / "guide_balance" / "reactions"))
from relay import past, strip, tape_graph

GATEWAYS = (0, 1, 7)


def best(samples, which):
    counts = defaultdict(Counter)
    for (port, arm), record in samples.items():
        answer = {"port": port, "arm": arm, "pair": (port, arm)}[which]
        counts[record][answer] += 1
    return sum(max(group.values()) for group in counts.values())


def run():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    chart, cases = data["roster"], data["cases"]
    x, y, w, early = (data[s] for s in ("X", "Y", "W", "opening"))
    shutter = data["shutter"]
    late, clocks = shutter[-2], [early, *shutter]
    assert len(shutter) == 8 and shutter[-1] == w and data["delayTrigger"] == shutter[4]
    assert data["inputs"] == chart[str(x)][0] and len(set(clocks)) == len(clocks)
    assert not set(clocks).intersection({u for a in data["arms"] for u in a})
    # This is the same marked issuing/receiving chart that gives the two
    # gateway words in the parent experiment.
    for path, expected in zip(
        data["arms"], (((0, 0, 1), (1, 7, 7)), ((1, 7, 1), (1, 0, 1)))
    ):
        labels = tuple(
            GATEWAYS[chart[str(u)][0].index(v)] for u, v in zip(path, path[1:])
        )
        back = tuple(
            GATEWAYS[chart[str(v)][0].index(u)] for u, v in zip(path, path[1:])
        )
        assert (labels, back) == expected

    views, time_words, examples, payments = defaultdict(dict), defaultdict(set), {}, {}
    common_stock = None
    for key, row in cases.items():
        i, a, disclosure, timing = key.split("/")
        i, a = int(i), int(a)
        path, source = data["arms"][a], data["inputs"][i]
        books, opening = row["books"], row["opening"]
        par, issues, receipts, credit = tape_graph(books, chart)
        pe = {end: ticket for ticket, (end, _) in receipts.items()}
        assert opening[str(w)] == [0, chart[str(w)][0].index(early), 0]
        assert (early, w, 1) in issues and (late, w, 1) in issues
        # Every closing relay receives its predecessor's payment before its
        # own payment to its successor. Nothing else pays that closing line.
        for p, u, v in zip(shutter, shutter[1:], shutter[2:]):
            recv = receipts[p, u, 1][0]
            assert recv in past(par, issues[u, v, 1][0])
        open_e = receipts[early, w, 1][0]
        close_e = receipts[late, w, 1][0]
        assert credit[open_e] == 1 and open_e in past(par, close_e)
        if timing != "blank":
            holes = set(row["spareVacancies"])
            assert holes == set(chart[str(source)][0]) - {x}
            assert all(opening[str(u)][0] == 0 for u in holes)
            assert opening[str(source)][0] == opening[str(x)][0] == 1
            # Isolate the three source payments before X forwards. Compare
            # scientific holdings after all three to their common preparation.
            settled_science = frozenset(row["parked"]) | holes
            if common_stock is None:
                common_stock = settled_science
            assert settled_science == common_stock
            word = [u % 8 for u in bytes.fromhex(books[str(source)])]
            h = opening[str(source)][1]
            assert word[:3] == [(h + k) % 3 for k in range(3)]
            first = receipts[source, x, 1][0]
            assert first == (x, 1) and pe[first][0] == source
            last = first
            for p, q in zip(path, path[1:]):
                send, _ = issues[p, q, 1]
                # Source and X can use the same bond in opposite directions.
                # If the selected source paid q among its three standards,
                # the scientific continuation is its *second* directed ticket.
                if p == source:
                    send, _ = issues[p, q, 2]
                    last_ticket = (p, q, 2)
                else:
                    last_ticket = (p, q, 1)
                assert last in past(par, send)
                last = receipts[last_ticket][0]
            assert last == (y, 1)
            assert last in past(par, issues[y, w, 1][0])
            science, mask = receipts[y, w, 1]
            assert credit[science] == (2 if timing == "prompt" else 3)
            assert (science in past(par, close_e)) == (timing == "prompt")
            assert (close_e in past(par, science)) == (timing == "delayed")
            expect = (1 << i) if disclosure in ("input", "both") else 0
            if disclosure in ("arm", "both") and a == 0:
                expect |= 8
            assert mask == expect
        else:
            assert (
                (y, w, 1) not in receipts
                and str(x) not in books
                and str(y) not in books
            )
        assert credit[close_e] == (3 if timing == "prompt" else 2)
        unmarked = cases[f"{i}/{a}/silent/{timing}"]["books"]
        assert {u: strip(text) for u, text in books.items()} == unmarked
        # The complete W panel contains its opening and entire paid journal.
        # Extra payouts after the shutter are present in the clearance view.
        for panel, stations in (("W", [w]), ("W-and-clocks", clocks)):
            full = tuple(
                (tuple(opening[str(u)]), books.get(str(u), "")) for u in stations
            )
            views[panel, disclosure, timing][i, a] = full
        before_close = books[str(w)][: 2 * close_e[1]]
        views["shutter", disclosure, timing][i, a] = before_close
        time_words[timing].add(strip(books[str(w)]))
        if timing == "prompt" and disclosure == "silent":
            payments[i, a] = len(issues)
        if i == a == 0 and disclosure in ("silent", "both"):
            examples[f"{disclosure}/{timing}"] = dict(
                witnessBook=books[str(w)],
                throughShutter=before_close,
                shutterCredit=credit[close_e],
                scienceCredit=(
                    credit[receipts[y, w, 1][0]] if (y, w, 1) in receipts else None
                ),
            )

    result, overlaps = {}, {}
    profiles = {
        "silent": (2, 3, 1),
        "input": (6, 3, 3),
        "arm": (2, 6, 2),
        "both": (6, 6, 6),
    }
    for marks, expected in profiles.items():
        for panel in ("W", "W-and-clocks", "shutter"):
            for timing in ("prompt", "delayed", "blank"):
                samples = views[panel, marks, timing]
                assert len(samples) == 6
                actual = tuple(
                    best(samples, field) for field in ("port", "arm", "pair")
                )
                clear = timing == "blank" or (
                    panel == "shutter" and timing == "delayed"
                )
                assert actual == (profiles["silent"] if clear else expected)
        result[marks] = dict(zip(("input", "arm", "pair"), expected))
        panel = views["W-and-clocks", marks, "prompt"]
        overlaps[marks] = {
            f"{GATEWAYS[i]}/{GATEWAYS[j]}": int(panel[i, 0] == panel[j, 1])
            for i in range(3)
            for j in range(3)
            if i != j
        }
        assert set(overlaps[marks].values()) == {int(marks == "silent")}
    assert all(len(words) == 1 for words in time_words.values())
    assert [set(payments[i, a] for i in range(3)) for a in range(2)] == [{26}, {20}]
    return dict(
        witness=w,
        sciencePayer=y,
        referencePayers=[early, late],
        completePromptScoresOutOfSix=result,
        physicalGatewayLabels=list(GATEWAYS),
        examples=examples,
        crossInputOverlapsOnWitnessAndClockBooks=overlaps,
        totalPromptPaymentsByArm=[26, 20],
    )


if __name__ == "__main__":
    result = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if sys.argv[1:] == ["--record"]:
        path.write_text(result)
    assert path.read_text() == result
    print(
        "72 exposures, all directed tickets, and complete witness/clock scores verified."
    )
