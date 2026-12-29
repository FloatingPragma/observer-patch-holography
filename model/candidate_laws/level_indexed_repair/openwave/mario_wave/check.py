"""Reconstruct the exposures from both ends of the ordinary payments, offline."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from gzip import decompress
import json
from os.path import commonprefix
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE, CENTRE = 2, 0


def transcribe(graph, books):
    paid, received = defaultdict(list), defaultdict(list)
    by_clock = defaultdict(list)
    for u, book in books.items():
        near, priority = graph[u]
        credit = 0
        for word in book:
            door, mask = word & 7, word >> 3
            if door < 3:
                if near[door] in books:
                    paid[u, near[door]].append((mask, credit))
            else:
                assert 3 <= door < 6
                v = priority[door - 3]
                credit += 1
                received[v, u].append((mask, credit))
                by_clock[u].append((v, mask))
    assert paid.keys() == received.keys()
    for edge, out in paid.items():
        assert [x for x, _ in out] == [x for x, _ in received[edge]]
    return paid, received, by_clock


def amplitude(graph, books, keep):
    """Eliminate the three local balances. Each relay counts with its own multiplicity."""

    @cache
    def q(u, n):
        if n <= 0:
            word = books[u][0]
            assert u % 2 == 0 and (word & 7) < 3
            return Fraction((word & 7) - 1)
        centre = q(u, n - 1)
        differences = sum(
            3 * centre - sum(q(w, n - 1) for w in graph[v][0]) for v in graph[u][0]
        )
        momentum = centre - q(u, n - 2) if keep else 0
        return centre + momentum - differences / 9

    return q


def check():
    record = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    assert (
        record["source"],
        record["centre"],
        record["level"],
        record["seed"],
        record["placement"],
    ) == (SOURCE, CENTRE, 1, 1477, 1)
    assert [(x["stock"], x["reversePriority"]) for x in record["series"]] == [
        (4, False),
        (4, True),
        (3, True),
    ]
    decoder = {(True, True): 0, (True, False): 1, (False, True): 2}
    panels = []
    for series in record["series"]:
        stock = series["stock"]
        graph = {int(u): v for u, v in series["graph"].items()}
        observed = []
        collection = defaultdict(list)
        for arm in series["arms"]:
            books = {int(u): bytes.fromhex(seq) for u, seq in arm["books"].items()}
            assert books.keys() == graph.keys()
            paid, incoming, clocks = transcribe(graph, books)
            side = books[SOURCE][0] & 7
            assert side < 3
            debits = sum(len(incoming[SOURCE, v]) for v in graph[SOURCE][0])
            n = len(clocks[SOURCE])
            assert stock + n - debits == 1
            assert (n, debits) == ((579, 582) if stock == 4 else (389, 391))
            forecast = graph[SOURCE][0][(side + debits) % 3]

            # The post-clearance endpoints are withheld when forecasting.
            probe = {int(u): bytes.fromhex(seq) for u, seq in arm["probe"].items()}
            assert len(probe) == 2 and all(len(w) == 1 for w in probe.values())
            (v,) = probe.keys() - {SOURCE}
            issue, receipt = probe[SOURCE][0], probe[v][0]
            assert issue & 7 < 3 and 3 <= receipt & 7 < 6
            assert graph[SOURCE][0][issue & 7] == v == forecast
            assert (
                graph[v][1][(receipt & 7) - 3] == SOURCE and issue >> 3 == receipt >> 3
            )

            row = {
                "firstDoor": side,
                "creditsAt2": n,
                "debitsAt2": debits,
                "probeReceiver": v,
                "probeCredit": len(clocks[v]) + 1,
            }
            if stock == 4:
                marks = [clocks[7][367], clocks[17][391]]
                assert all(mask == 31 for _, mask in marks)
                pair = [u for u, _ in marks]
                inferred = decoder[pair[0] == 2, pair[1] == 22]
                assert graph[SOURCE][0][inferred] == v
                row["latePayers"] = pair
                for key, keep in [("kept", True), ("overwritten", False)]:
                    q = amplitude(graph, books, keep)
                    trace = [str(q(CENTRE, j)) for j in range(4)]
                    for listener in graph[CENTRE][0]:
                        out = paid[CENTRE, listener]
                        rec = incoming[CENTRE, listener]
                        reports = arm["signed"][key][str(listener)]
                        assert len(reports) == len(trace)
                        for k, (ordinal, sent, credit, value) in enumerate(reports):
                            assert ordinal > 0 and trace[k] == value
                            assert sent == 3 * k
                            assert credit == sent + graph[listener][1].index(CENTRE) + 1
                            assert (sent, credit) == (
                                out[ordinal - 1][1],
                                rec[ordinal - 1][1],
                            )
                    row[key] = trace
                for u in [CENTRE, *graph[CENTRE][0]]:
                    collection[u].append(books[u])
            else:
                assert not arm["signed"]
            observed.append(row)
        assert sorted(r["firstDoor"] for r in observed) == [0, 1, 2]
        panel = {
            "stock": stock,
            "reversePriority": series["reversePriority"],
            "arms": observed,
        }
        if collection:
            prefix = {u: commonprefix(xs) for u, xs in collection.items()}
            panel["identicalCredits"] = {
                str(u): sum((w & 7) >= 3 for w in seq) for u, seq in prefix.items()
            }
            assert min(panel["identicalCredits"].values()) >= 367
            amplitudes = [Fraction(r["kept"][3]) for r in observed]
            radius = (max(amplitudes) - min(amplitudes)) / 2
            assert radius == Fraction(41, 243)
            panel["amplitudeRadius"] = str(radius)
        panels.append(panel)
    return panels


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run the checks with assertions enabled.")
    rows = check()
    print(json.dumps(rows, ensure_ascii=False, indent=2))
