"""Read the granted probe, capture and work from the bilateral journals."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))
from read_recovery import after_source, book, incidence, load  # noqa: E402

ROUTES = {
    "off": (),
    "two": (2,),
    "seven": (7,),
    "both": (2, 7),
    "reverse": (7, 2),
    "hold": (2,),
}
MARKERS = (15, 30, 28, 51)


def decode(start, sink, row, mode):
    cursor = start
    received_at_gate = Counter()
    balance = Counter(MARKERS)
    balance.update(ROUTES[mode])
    task_tickets = []
    for phase in ("probe", "tasks"):
        words = book(row[phase])
        events, _, _, sends, hits, _, _ = incidence(cursor, words)
        for ticket, i in sends.items():
            h, side, _ = ticket
            v = cursor[h]["near"][side]
            balance[h] -= 1
            balance[v] += 1
            if v != sink:
                assert ticket in hits
                r = events[hits[ticket]]
                assert r[0] == v and r[5] == events[i][5]
            if phase == "probe":
                assert h not in (15, 30)
                if v in (15, 30):
                    received_at_gate[v] += 1
            else:
                assert h in (15, 30) and v != sink
                task_tickets.append(
                    dict(
                        ticket=list(ticket),
                        issue=list(events[i][:3]),
                        receipt=list(r[:3]),
                    )
                )
        assert min(balance.values()) >= 0
        cursor = after_source(cursor, words)
    assert sum(received_at_gate.values()) + balance[sink] == len(ROUTES[mode])
    paid = Counter(x["issue"][0] for x in task_tickets)
    assert paid == (Counter() if mode == "hold" else received_at_gate)
    for h in MARKERS:
        versions = [st[h]["credit"] + st[h]["debit"] for st in (start, cursor)]
        assert versions == row["marks"][str(h)]
    balance.update(MARKERS)
    assert {str(h): n for h, n in balance.items() if n} == row["held"]
    # The post-window cleanup can have many tickets. Check the ordered headings
    # at every paying home, the entire payload stream at every receiving side
    # and conservation all the way to absorption.
    clear = book(row["clear"])
    inputs, outputs = defaultdict(bytearray), defaultdict(bytearray)
    for h, history in clear.items():
        hand = cursor[h]["hand"]
        for w in history:
            op = w & 7
            if op < 3:
                assert op == hand
                hand = (hand + 1) % 3
                v = cursor[h]["near"][op]
                outputs[h, v].append(w >> 3)
                balance[h] -= 1
                balance[v] += 1
            else:
                u = cursor[h]["priority"][op - 3]
                inputs[u, h].append(w >> 3)
    assert {k: v for k, v in outputs.items() if k[1] != sink} == inputs
    assert {h: n for h, n in balance.items() if n} == {sink: 8 + len(ROUTES[mode])}
    return dict(
        earned=[received_at_gate[h] for h in (15, 30)],
        paid=[paid[h] for h in (15, 30)],
        receipts=task_tickets,
    )


def weights(signs, labels, target):
    # A + Bt is the entire probability throughout the faithful exposure family.
    return [
        str(Fraction(sum(value == target for value in labels), 16)),
        str(
            Fraction(
                sum(
                    sign
                    for sign, value in zip(signs, labels, strict=True)
                    if value == target
                ),
                16,
            )
        ),
    ]


def controlled_comparison(funding, counts, signs, readings):
    """Equal-magnitude transfers preserve the distribution of placement scores."""
    pairs = list(combinations(range(16), 2))
    output = {}
    for mode in ("two", "seven"):
        total = [sum(readings[m, mode]["paid"]) for m in range(16)]
        positive = weights(signs, total, 1)
        assert all(n in (0, 1) for n in total)
        options = []
        for p, q in combinations(pairs, 2):
            if len(set(p + q)) != 4 or sorted(counts[m] for m in p) != sorted(
                counts[m] for m in q
            ):
                continue
            if any(
                sum(funding[m][i] for m in p) != sum(funding[m][i] for m in q)
                for i in range(4)
            ):
                continue
            diff = sum(total[m] for m in p) - sum(total[m] for m in q)
            if diff:
                options.append((p if diff > 0 else q, q if diff > 0 else p, abs(diff)))
        by_home = {}
        for i, home in enumerate((0, 2, 4, 6)):
            rates = {}
            for bit in (0, 1):
                cases = [m for m in range(16) if funding[m][i] == bit]
                assert len(cases) == 8 and sum(signs[m] for m in cases) == 0
                rates["funded" if bit else "unfunded"] = [
                    str(Fraction(sum(total[m] for m in cases), len(cases))),
                    str(Fraction(sum(signs[m] * total[m] for m in cases), len(cases))),
                ]
            by_home[str(home)] = rates
        output[mode] = dict(
            totalSuccessInterceptSlope=positive,
            totalByMask=total,
            successGivenSourceBit=by_home,
        )
        if options:
            up, down, diff = sorted(options, key=lambda x: (-x[2], x[0], x[1]))[0]
            # From uniform use plus one thirty-second on each rising mask and
            # minus one thirty-second on each falling mask, then reverse those signs.
            pops = []
            for direction in (1, -1):
                p = [
                    Fraction(1, 16) + direction * Fraction((m in up) - (m in down), 32)
                    for m in range(16)
                ]
                assert sum(p) == 1 and min(p) > 0
                counts_hist = Counter()
                for m, weight in enumerate(p):
                    counts_hist[counts[m]] += weight
                pops.append((sum(p[m] * total[m] for m in range(16)), p, counts_hist))
            assert sorted(pops[0][1]) == sorted(pops[1][1])
            assert pops[0][2] == pops[1][2]
            for group in set(counts):
                assert sorted(
                    pops[0][1][m] for m in range(16) if counts[m] == group
                ) == sorted(pops[1][1][m] for m in range(16) if counts[m] == group)
            assert all(
                sum(pops[0][1][m] * funding[m][i] for m in range(16))
                == sum(pops[1][1][m] * funding[m][i] for m in range(16))
                for i in range(4)
            )
            assert pops[0][0] - pops[1][0] == Fraction(diff, 16)
            output[mode].update(
                increase=up,
                decrease=down,
                successOnTwoPopulations=[str(z[0]) for z in pops],
            )
    return output


def read():
    data = load(HERE / "books.json.gz")
    orig = load(HERE.parent / "books.json.gz")
    results = {}
    for seed in (1502, 1503):
        raw = data[str(seed)]
        sites = {int(h): x for h, x in (orig if seed == 1502 else raw)["sites"].items()}
        expected_modes = set(ROUTES) if seed == 1502 else {"two", "seven"}
        masks = range(16)
        assert set(raw["cases"]) == {
            f"{m}/{mode}" for m in masks for mode in expected_modes
        }
        readings = {}
        signs, counts, funding = [], [], []
        for m in masks:
            old = (
                orig["modes"]["location"]["runs"][str(m)]["words"]
                if seed == 1502
                else raw["sourceWords"][str(m)]
            )
            state = after_source(sites, book(old))
            counted = {
                h: state[h]["debit"] - state[h]["credit"] - 3 for h in (0, 2, 4, 6)
            }
            assert set(counted.values()) <= {0, 1}
            x, y = counted[4] + counted[6], counted[0] + counted[2]
            counts.append((x, y))
            funding.append(tuple(counted[h] for h in (0, 2, 4, 6)))
            signs.append((-1) ** (x + y))
            for mode in expected_modes:
                r = decode(state, raw["sink"], raw["cases"][f"{m}/{mode}"], mode)
                readings[m, mode] = r
            if seed == 1502:
                assert readings[m, "hold"]["earned"] == readings[m, "two"]["earned"]
                assert readings[m, "both"]["earned"] == readings[m, "reverse"]["earned"]
                for mode in expected_modes:
                    for receipt in readings[m, mode]["receipts"]:
                        assert (
                            receipt["receipt"][0]
                            == {15: 28, 30: 51}[receipt["issue"][0]]
                        )
        focus = {
            str(m): {mode: readings[m, mode] for mode in ("two", "seven")}
            for m in (0, 3)
        }
        results[str(seed)] = dict(focus=focus)
        assert counts[0] == (2, 2) and counts[3] == (2, 0)
        assert (
            weights(signs, counts, counts[0])
            == weights(signs, counts, counts[3])
            == ["1/16", "1/16"]
        )
        assert all(sign == (-1) ** m.bit_count() for m, sign in enumerate(signs))
        panel = {}
        for mode in sorted(expected_modes):
            rows = [readings[m, mode]["paid"] for m in masks]
            classes = sorted(set(map(tuple, rows)))
            panel[mode] = dict(
                paidAt15And30=rows,
                probabilityInterceptSlope={
                    str(c): weights(signs, list(map(tuple, rows)), c) for c in classes
                },
            )
            if seed == 1502:
                assert all(
                    v[1] == "0"
                    for v in panel[mode]["probabilityInterceptSlope"].values()
                )
        results[str(seed)]["panel"] = panel
        if seed == 1503:
            results[str(seed)]["counterfactual"] = controlled_comparison(
                funding, counts, signs, readings
            )
            continue
        assert panel["two"]["probabilityInterceptSlope"][str((1, 0))] == ["1/4", "0"]
        assert panel["seven"]["probabilityInterceptSlope"][str((1, 0))] == ["1/2", "0"]
        assert [m for m in masks if sum(readings[m, "both"]["paid"]) == 1] == [1, 5]
        assert all(
            sum(readings[m, mode]["paid"]) == 1
            for m in masks
            for mode in ("two", "seven")
        )
        results[str(seed)]["panel"] = panel
    return results


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = json.dumps(read(), sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(data)
    assert data == path.read_text()
    print(
        "All captures, task and holding controls, local dates and tilt probabilities verified."
    )
