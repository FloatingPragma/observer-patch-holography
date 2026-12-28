"""Read the native switched-source experiment without using a simulator clock."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from count_rate import SCALE, load, rounded_rates  # noqa: E402


def counts(sites, words, donor):
    sent = {}
    received = defaultdict(bytearray)
    at = {}
    for who, encoded in words.items():
        h = int(who)
        row = sites[h]
        hand = row["hand"]
        gets = issues = 0
        out = [bytearray(), bytearray(), bytearray()]
        for op in bytes.fromhex(encoded):
            side = op & 7
            if side < 3:
                assert side == hand
                hand = (side + 1) % 3
                issues += 1
                out[side].append(op >> 3)
            else:
                source = row["priority"][side - 3]
                assert source >= 0
                received[source, h].append(op >> 3)
                gets += 1
        assert issues - gets == (64 if h == donor else 0)
        for j, data in enumerate(out):
            if data:
                sent[h, row["near"][j]] = data
        row["hand"] = hand
        at[h] = gets
    absorbed = 0
    for edge, payload in sent.items():
        if edge[1] not in sites:
            absorbed += len(payload)
        else:
            assert received.pop(edge) == payload
    assert not received and absorbed == 64
    return at


def run():
    data = load(HERE / "switch-books.json.gz")
    result = {}
    for level, case in data.items():
        base = {int(h): row for h, row in case["sites"].items()}
        rim = case["rim"]
        for i, h in enumerate(rim):
            assert (
                sum(v in rim for v in base[h]["near"]) == 2
                and rim[i - 1] in base[h]["near"]
            )
        a, b = rim[0], rim[4]
        rates = rounded_rates(base, (a, b), (a, b), level=level)
        totals = {}
        for label, order in (("ab", (a, b)), ("ba", (b, a))):
            sites = {h: dict(v) for h, v in base.items()}
            blocks = case["books"][label]
            assert len(blocks) == 4
            total = []
            for i, donor in enumerate(order):
                halves = [
                    counts(sites, block, donor) for block in blocks[2 * i : 2 * i + 2]
                ]
                measured = [sum(half.get(h, 0) for half in halves) for h in (a, b)]
                for value, h in zip(measured, (a, b), strict=True):
                    rate = rates[h]
                    assert (
                        abs(value * SCALE - 128 * rate["perDonor"][donor])
                        + 128 * rate["error"]
                        <= rate["whenClear"]
                    )
                total.append(
                    dict(
                        donor=donor,
                        after64=[halves[0].get(h, 0) for h in (a, b)],
                        after128=measured,
                        clockRatio=str(Q(*measured)),
                        withAdmissions=str(
                            Q(
                                measured[0] + 128 * (donor == a),
                                measured[1] + 128 * (donor == b),
                            )
                        ),
                    )
                )
            totals[label] = total
        # Confluence concerns the endpoint after admitting the same units.
        assert [sum(v["after128"][i] for v in totals["ab"]) for i in (0, 1)] == [
            sum(v["after128"][i] for v in totals["ba"]) for i in (0, 1)
        ]

        # Every admissible value inside the independent numerical enclosures
        # gives the same sign of this cross-product of receipt rates.
        def lo(h, v):
            return rates[h]["perDonor"][v] - rates[h]["error"]

        def hi(h, v):
            return rates[h]["perDonor"][v] + rates[h]["error"]

        assert min(lo(h, v) for h in (a, b) for v in (a, b)) > 0
        assert lo(a, a) * lo(b, b) > hi(a, b) * hi(b, a)
        for rounds in totals.values():
            by_donor = {s["donor"]: Q(s["clockRatio"]) for s in rounds}
            assert by_donor[a] > by_donor[b]
        result[level] = dict(
            workingHomes=len(base),
            rim=rim,
            owners=[a, b],
            scale=SCALE,
            rates=rates,
            observations=totals,
        )
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    value = run()
    out = HERE / "switch-readings.json"
    if args.record:
        out.write_text(json.dumps(value, indent=2) + "\n")
    assert json.loads(out.read_text()) == json.loads(json.dumps(value))
    print(
        "All source-switch journals and two-owner receipt-ratio predictions verified."
    )
