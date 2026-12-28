"""Date fully matched round trips using only the archived route observers' original words."""

import argparse
from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass
import gzip
import json
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIMIT = 24


@dataclass(frozen=True)
class End:
    version: int
    credit: int
    payload: int


class Records:
    def __init__(self, books, roster):
        self.out = defaultdict(list)
        self.inc = defaultdict(list)
        for s, encoded in books.items():
            u = int(s)
            ports, receiving = roster[s]
            credit = 0
            for version, b in enumerate(bytes.fromhex(encoded), 1):
                slot = b % 8
                if slot >= 3:
                    assert slot < 6
                    credit += 1
                    self.inc[receiving[slot - 3], u].append(
                        End(version, credit, b // 8)
                    )
                else:
                    self.out[u, ports[slot]].append(End(version, credit, b // 8))
        nodes = set(map(int, books))
        for u, v in self.out.keys() | self.inc.keys():
            if u in nodes and v in nodes:
                outs, ins = self.out[u, v], self.inc[u, v]
                assert [x.payload for x in outs] == [y.payload for y in ins]
        self.issued_at = {k: [e.version for e in rec] for k, rec in self.out.items()}

    def echo(self, path, rank, reply):
        """Rank is one-based; reply 0 is silent, 1 prompt and 2 skip one eligible ticket."""
        if reply == 0:
            return None
        route = path + path[-2::-1]
        leg = []
        for i, (u, v) in enumerate(zip(route, route[1:])):
            previous = leg[-1]["receiptVersion"] if leg else 0
            offset = (
                rank - 1
                if i == 0
                else bisect_right(self.issued_at.get((u, v), ()), previous)
            )
            if i == len(path) - 1:
                offset += reply - 1
            if offset >= len(self.out[u, v]):
                return None
            sent, taken = self.out[u, v][offset], self.inc[u, v][offset]
            assert sent.payload == taken.payload and sent.version > previous
            leg.append(
                dict(
                    u=u,
                    v=v,
                    ordinal=offset + 1,
                    issueCredit=sent.credit,
                    receiptCredit=taken.credit,
                    issueVersion=sent.version,
                    receiptVersion=taken.version,
                )
            )
        waits = [b["issueCredit"] - a["receiptCredit"] for a, b in zip(leg, leg[1:])]
        assert min(waits, default=0) >= 0
        start, end = leg[0]["issueCredit"], leg[-1]["receiptCredit"]
        assert end > start
        return dict(
            start=start,
            end=end,
            elapsed=end - start,
            wait=waits[len(path) - 2],
            waits=waits,
            legs=leg,
        )


def check():
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    prior = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    assay = runpy.run_path(str(HERE.parent / "check.py"))
    proof = assay["checked"]()
    route = raw["5"]["route"]
    caller, source = route[0], route[-1]
    costs = {}
    results = {}
    blank_count = 0
    for width, case in raw.items():
        assert case["route"] == route and len(route) == 9 and len(set(route)) == 9
        for p in case["panels"]:
            g, priority = p["guide"], p["priority"]
            science = next(
                x
                for x in prior["panels"]
                if (x["guide"], x["priority"]) == (g, priority)
            )
            assert p["roster"] == {str(u): science["roster"][str(u)] for u in route}
            assert len(p["work"]) == 2 and {x["sourceFirst"] for x in p["work"]} == {
                True,
                False,
            }
            for work in p["work"]:
                registered = next(
                    v
                    for v in science["runs"]
                    if (v["source"], v["probe"], v["sourceFirst"])
                    == (0, 0, work["sourceFirst"])
                )
                assert all(registered[key] == value for key, value in work.items())
                price = assay["task_price"](
                    work["task"],
                    science["roster"],
                    proof["detector"],
                    proof["taskPayee"],
                )
                assert (
                    sum(
                        assay["read_books"](leg, science["roster"])[1].total()
                        for leg in work["legs"]
                    )
                    == 10
                )
                assert (
                    costs.setdefault(g, price)
                    == price
                    == proof["localPriceMatrices"][g][0][0]
                )
            for trial in p["trials"]:
                c, n = trial["caller"], trial["dose"]
                path = route if c == caller else list(reversed(route))
                assert path[0] == c
                rec = Records(trial["books"], p["roster"])
                if not n:
                    assert all(not b for b in trial["books"].values())
                    assert rec.echo(path, 1, 1) is None
                    blank_count += 1
                    continue
                for hops in (4, 8):
                    active = path[: hops + 1]
                    for reply in (1, 2):
                        for rank in range(1, LIMIT + 1):
                            result = rec.echo(active, rank, reply)
                            assert result
                            key = (int(width), g, priority, c, n, hops, reply, rank)
                            assert key not in results
                            results[key] = result
    assert len(results) == 3072 and blank_count == 16
    assert costs == {0: 1, 1: 0}
    assert (
        caller == proof["probes"][0]
        and source == proof["sources"][0]
        and proof["signOrder"][0] == 1
    )

    # State every enrolled exposure, including ranks that merged at a paid return.
    panels = []
    for width in (5, 9):
        for priority in (0, 1):
            for c in (caller, source):
                for n in (384, 768):
                    for hops in (4, 8):
                        for reply in (1, 2):
                            arms = [
                                [
                                    results[width, g, priority, c, n, hops, reply, r]
                                    for r in range(1, LIMIT + 1)
                                ]
                                for g in (0, 1)
                            ]
                            first = [a[0] for a in arms]
                            # Dose and collar controls are checked on the entire first causal chain.
                            assert all(
                                first[g]
                                == results[5, g, priority, c, 384, hops, reply, 1]
                                for g in (0, 1)
                            )
                            if width == 5 and n == 384:
                                panels.append(
                                    dict(
                                        caller=c,
                                        priority=priority,
                                        reflector=first[0]["legs"][hops - 1]["v"],
                                        replyOrdinal=reply,
                                        firstElapsed=[x["elapsed"] for x in first],
                                        firstReflectorWait=[x["wait"] for x in first],
                                        elapsedByLaunch=[
                                            [x["elapsed"] for x in a] for a in arms
                                        ],
                                        distinctReturnedTickets=[
                                            len({x["legs"][-1]["ordinal"] for x in a})
                                            for a in arms
                                        ],
                                    )
                                )
    matched = sum(
        results[w, 0, p, c, n, h, 1, r]["elapsed"]
        == results[w, 1, p, c, n, h, 1, r]["elapsed"]
        for w in (5, 9)
        for p in (0, 1)
        for c in (caller, source)
        for n in (384, 768)
        for h in (4, 8)
        for r in range(1, LIMIT + 1)
    )
    a, b = [results[5, g, 0, caller, 384, 8, 1, 1] for g in (0, 1)]
    assert a["elapsed"] == b["elapsed"] == 92 and a["waits"] == b["waits"]
    assert all(
        x["ordinal"] == y["ordinal"] for x, y in zip(a["legs"], b["legs"], strict=True)
    )
    assert [results[5, g, 0, source, 384, 8, 1, 1]["elapsed"] for g in (0, 1)] == [
        62,
        62,
    ]
    assert [results[5, g, 1, caller, 384, 8, 1, 1]["elapsed"] for g in (0, 1)] == [
        94,
        93,
    ]
    return dict(
        source=source,
        probe=caller,
        sourceSign=1,
        probeSign=1,
        detector=proof["detector"],
        workPrices=[costs[0], costs[1]],
        route=route,
        startsPerPanel=LIMIT,
        positiveDoseChains=len(results),
        verifiedEmptyPulseBooks=blank_count,
        pairedPromptElapsedMatches=matched,
        pairedPromptComparisons=768,
        standardForwardTickets=a["legs"],
        exchangedForwardTickets=b["legs"],
        forwardWaitsBothGuides=a["waits"],
        panelsAtDose384Width5=panels,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    assert __debug__
    doc = check()
    out = json.dumps(doc, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(out)
    assert path.read_text() == out
    print(
        f"{doc['positiveDoseChains']} registered chains, {doc['verifiedEmptyPulseBooks']} empty pulses; "
        f"two-way first readings 92 and 62, work prices {doc['workPrices']}."
    )
