"""Match each freely routed payment to the next receipt on the receiver's own book."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from source_records import site_books  # noqa: E402
from read_beams import after_source, book, load  # noqa: E402

CALLER = 47
TARGETS = (13, 51)
STATIONS = (13, 15, 47, 51)


class Reader:
    def __init__(self, source):
        self.sites = {h: dict(row, sent=list(row["sent"])) for h, row in source.items()}
        self.seen_ports = defaultdict(set)

    def read(self, raw, start, donor_only=False):
        """A single excess fixes the causal ordering until capture or escape."""
        words = book(raw)
        pos = Counter()
        path = [start]
        legs = []
        h = start
        while pos[h] < len(words.get(h, b"")):
            src = self.sites[h]
            w = words[h][pos[h]]
            side = w & 7
            assert side < 3 and side == src["hand"]
            src["hand"] = (side + 1) % 3
            src["debit"] += 1
            src["sent"][side] += 1
            ticket = (h, side, src["sent"][side])
            issue = (h, src["debit"] + src["credit"], src["credit"])
            pos[h] += 1
            v = src["near"][side]
            self.seen_ports[h].add(v)
            receipt = None
            if v in self.sites:
                dst = self.sites[v]
                answer = words[v][pos[v]]
                assert (answer & 7) == 3 + dst["priority"].index(h)
                assert answer >> 3 == w >> 3
                dst["credit"] += 1
                receipt = (v, dst["debit"] + dst["credit"], dst["credit"])
                pos[v] += 1
            legs.append((ticket, issue, receipt))
            path.append(v)
            h = start if donor_only else v
        assert sum(pos.values()) == sum(map(len, words.values()))
        return path, legs


def reading(legs, departure, hit, end, grant):
    return dict(
        grant=grant,
        hops=end - departure,
        outboundHops=hit - departure,
        creditsSinceFirstIssue=legs[end - 1][2][2] - legs[0][1][2],
        creditsSinceLastIssue=legs[end - 1][2][2] - legs[departure][1][2],
        launch=legs[departure],
        atTarget=legs[hit - 1],
        answer=legs[hit],
        returned=legs[end - 1],
    )


def distances(ports, home):
    # Compare local issues and receipts from the registered complete turns.
    # An unseen fourth door would violate the specified three-door installation.
    prior = {home: 0}
    fringe = [home]
    for depth in range(1, 5):
        new = set()
        for h in fringe:
            assert len(ports[h]) == 3
            new.update(ports[h])
        fringe = new - prior.keys()
        prior.update({v: depth for v in fringe})
        if set(STATIONS) <= prior.keys():
            break
    return {h: prior[h] for h in STATIONS if h != home}


def interpret(seed, mask, run):
    source = site_books(seed, mask)
    observe = Reader(source)
    best = {}
    answered = Counter()
    categories = [0] * 5
    first = {}
    samples = {}
    all_hops = 0
    assert len(run["flights"]) == 64
    for n, raw in enumerate(run["flights"], 1):
        path, legs = observe.read(raw, CALLER)
        assert path[-1] not in source
        all_hops += len(legs)
        prev = {CALLER: 0}
        departed = 0
        reached = {}
        outcomes = set()
        shared = False
        for j, h in enumerate(path[1:], 1):
            if h in STATIONS:
                for a, i in prev.items():
                    if h == a:
                        continue
                    key = (a, h)
                    shortest = best.get(key)
                    if shortest is None or j - i < shortest["hops"]:
                        best[key] = dict(
                            hops=j - i,
                            grant=n,
                            path=path[i : j + 1],
                            sent=legs[i],
                            arrived=legs[j - 1],
                        )
                prev[h] = j
            if h in TARGETS:
                reached.setdefault(h, j)
            if h == CALLER:
                for target, hit in reached.items():
                    pulse = reading(legs, departed, hit, j, n)
                    assert pulse["creditsSinceLastIssue"] == 1
                    assert legs[hit][1][1] == legs[hit - 1][2][1] + 1
                    assert legs[hit][1][2] == legs[hit - 1][2][2]
                    outcomes.add(target)
                    if target not in first:
                        first[target] = pulse
                        samples[target] = (n, path[: j + 1], hit, departed)
                shared |= len(reached) == 2
                departed = j
                reached.clear()
        outcome = (13 in outcomes, 51 in outcomes, shared)
        categories[((False, False, False), (True, False, False), (False, True, False),
                    (True, True, False), (True, True, True)).index(outcome)] += 1
        answered.update(outcomes)
        answered["both"] += int(shared)
    measured = {h: distances(observe.seen_ports, h) for h in STATIONS}
    assert len(best) == 12
    misses = []
    for a, b in permutations(STATIONS, 2):
        pred = 4 if {a, b} == set(TARGETS) else 2
        assert measured[a][b] == pred
        if best[a, b]["hops"] != pred:
            misses.append([a, b, best[a, b]["hops"], pred])
    if mask in (0, 3) and seed in (1501, 1502):
        assert not misses
    result = dict(
        grants=64,
        categories=categories,
        hops=all_hops,
        answered=[answered[13], answered[51], answered["both"]],
        first=first,
        shortestMisses=misses,
    )
    if mask == 0 and seed in (1501, 1502):
        result["shortestSegments"] = {f"{a}-{b}": v for (a, b), v in best.items()}
        result["controls"] = check_controls(source, run, first, samples)
    return result


def check_controls(source, run, first, samples):
    outcomes = {}
    for target, (n, nominal, hit, departed) in samples.items():
        state = source
        for raw in run["flights"][: n - 1]:
            state = after_source(state, book(raw))
        for mode in ("held", "resume", "extra"):
            row = run["controls"][f"{target}/{mode}"]
            assert row["shot"] == n
            follow = Reader(state)
            path, legs = follow.read(row["toTarget"], CALLER)
            assert path == nominal[: hit + 1]
            assert legs[-1] == first[target]["atTarget"]
            before = legs[departed][1][2]
            while_held = follow.sites[CALLER]["credit"]
            assert while_held == before
            pilot, injected = follow.read(row["inserted"], 70, donor_only=True)
            markers = [leg for leg in injected if leg[2][0] == CALLER]
            if mode == "extra":
                assert len(injected) == 3 and len(set(pilot[1:])) == 3
                assert len(markers) == 1 and target not in pilot[1:]
            else:
                assert not injected
            onward, reply = follow.read(row["onward"], target)
            if mode == "held":
                assert not reply and row["finalStocks"][str(target)] == 2
                assert row["finalStocks"][str(CALLER)] == 1
                outcomes[f"{target}/{mode}"] = dict(
                    catcher=target, returnReceived=False
                )
            else:
                assert onward == nominal[hit:]
                assert row["finalStocks"][str(CALLER)] == 2 + len(markers)
                assert row["finalStocks"][str(target)] == 1
                span = reply[-1][2][2] - before
                assert span == 1 + len(markers)
                if mode == "resume":
                    assert (
                        reply[0] == first[target]["answer"]
                        and reply[-1] == first[target]["returned"]
                    )
                outcomes[f"{target}/{mode}"] = dict(
                    credits=span,
                    independentReceipts=markers,
                    answer=reply[0],
                    returned=reply[-1],
                )
    return outcomes


def verify():
    rows = load(HERE / "books.json.gz") | load(HERE / "held-books.json.gz")
    results = {
        key: interpret(*(int(x) for x in key.split("/")), entry)
        for key, entry in rows.items()
    }
    slope = {}
    for seed in (1499, 1500, 1501, 1502, 1503):
        arms = [results[f"{seed}/{m}"]["answered"] for m in range(16)]
        slope[seed] = {
            str(label): str(
                Fraction(
                    sum((-1) ** m.bit_count() * a[i] for m, a in enumerate(arms)),
                    16 * 64,
                )
            )
            for i, label in enumerate((13, 51, "both"))
        }
    vectors = {
        seed: [sum((-1)**m.bit_count()*results[f"{seed}/{m}"]["categories"][j] for m in range(16))
               for j in range(5)] for seed in (1499,1500,1501,1502,1503)
    }
    # The four opening response equations in relative class scores have
    # determinant one. Verify a rational inverse by reduction of actual rows.
    augmented = [[Fraction(x) for x in v[1:]]+[Fraction(1)] for v in list(vectors.values())[:4]]
    determinant = Fraction(1)
    for col in range(4):
        i = next(i for i in range(col, 4) if augmented[i][col])
        if i != col:
            augmented[i], augmented[col] = augmented[col], augmented[i]
            determinant *= -1
        pivot = augmented[col][col]
        determinant *= pivot
        augmented[col] = [x / pivot for x in augmented[col]]
        for i, row in enumerate(augmented):
            if i != col:
                k = row[col]
                augmented[i] = [a-k*b for a,b in zip(row,augmented[col],strict=True)]
    scores = [0]+[int(r[-1]) for r in augmented]
    assert scores == [0,-5,1,-8,-10] and determinant == 1
    projection = {k: sum(x*y for x,y in zip(v,scores,strict=True)) for k,v in vectors.items()}
    assert list(projection.values())[:4] == [1]*4
    return dict(arms=results, parityRateSlopes=slope, classSignedTotals=vectors,
                calibratedClassScores=scores, signedScoreTotals=projection)



if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(verify(), sort_keys=True, separators=(",", ":")) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print(
        "5,120 unrestricted discharges, all twelve pair minima, timed replies and intervention tickets verified."
    )
