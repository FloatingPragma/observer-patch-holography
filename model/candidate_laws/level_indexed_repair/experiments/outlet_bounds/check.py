"""Bound hidden exits using working-neighbour tickets and the emitter's cyclic hand."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import argparse
import sys
import json
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "openwave/collection"
sys.path.insert(0, str(HERE))
from control import recheck  # noqa: E402 - use the sibling module in isolated Python

OUTLETS = tuple(range(32, 38))
SINK = 40
RECORDED = tuple(k for k in range(113) if k != 56)
VARIANTS = (
    "reset",
    "prior",
    "priorWithBalances",
    "unorientedPrior",
    "unorientedWithBalances",
)


def local_book(z, u):
    first, last = z["start"][u : u + 2]
    return z["tape"][first:last]


def visible(z):
    """Each component of this readout is from a working neighbour, outside every possible mask."""
    near = z["near"]
    priority = z["priority"]
    cuts = z["cuts"]
    assert cuts.shape == (114, 41)
    readings = {}
    for h in OUTLETS:
        witnesses = [u for u in range(32) if h in near[u]]
        assert len(witnesses) == 2
        data = []
        for v in witnesses:
            words = local_book(z, v)
            codes = words & 7
            towards = near[v].tolist().index(h)
            heard = 3 + priority[v].tolist().index(h)
            assert sum(near[v] == h) == 1
            take = cuts[:, v]
            counts = []
            for op in (towards, heard):
                prefix = np.r_[0, np.cumsum(codes == op)]
                counts.append(np.diff(prefix[take]).tolist())
            credits = np.cumsum(codes >= 3)
            hits = np.flatnonzero(codes == heard)
            marks = [
                dict(
                    ordinal=j,
                    entry=int(i) + 1,
                    credit=int(credits[i]),
                    mask=int(words[i]) >> 3,
                )
                for j, i in enumerate(hits, 1)
                if take[0] <= i < take[-1]
            ]
            data.append(dict(observer=v, paid=counts[0], heard=counts[1], marks=marks))
        readings[h] = data
    return readings


def possible(cursors, working_counts, doors, outlet, minimum):
    """All local cyclic strings with these observed working-door counts, including empty strings."""
    lo = max(0, max(working_counts) - 1, minimum)
    hi = min(working_counts) + 1
    end = set()
    exit_counts = set()
    for cursor, x in product(cursors, range(lo, hi + 1)):
        length = sum(working_counts) + x
        q, r = divmod(length, 3)
        nums = [q + int((j - cursor) % 3 < r) for j in range(3)]
        if nums[outlet] == x and [nums[j] for j in doors] == working_counts:
            end.add((cursor + length) % 3)
            exit_counts.add(x)
    return sorted(exit_counts), end


def decode(readings, mounted_chart):
    """Predict before opening terminal journals. A mounted chart is optional by variant."""
    out = {}
    for h, peers in readings.items():
        mounted = (
            tuple(mounted_chart[h].tolist().index(p["observer"]) for p in peers)
            if mounted_chart is not None
            else None
        )
        # Rotations of a cyclic sequence are already in the unknown initial hand.
        # The orientation-free instrument only names its two witnesses, in increasing ID order.
        unoriented = ((0, 1), (1, 0))
        states = {
            v: {
                order: {0, 1, 2}
                for order in (unoriented if v.startswith("unoriented") else (mounted,))
            }
            for v in VARIANTS
            if mounted is not None or v.startswith("unoriented")
        }
        records = []
        for k in range(113):
            heard = [p["heard"][k] for p in peers]
            net = sum(p["paid"][k] for p in peers) - sum(heard)
            row = {}
            for variant in states:
                updated = {}
                numbers = set()
                for order, cursors in states[variant].items():
                    if variant == "reset":
                        cursors = {0, 1, 2}
                    (outlet,) = set(range(3)) - set(order)
                    minimum = (
                        net
                        if variant in ("priorWithBalances", "unorientedWithBalances")
                        else 0
                    )
                    allowed, ends = possible(cursors, heard, order, outlet, minimum)
                    if ends:
                        updated[order] = ends
                        numbers.update(allowed)
                assert numbers
                states[variant] = updated
                row[variant] = sorted(numbers)
            assert set(row["unorientedWithBalances"]) <= set(row["unorientedPrior"])
            if mounted is not None:
                assert (
                    set(row["priorWithBalances"])
                    <= set(row["prior"])
                    <= set(row["reset"])
                )
                assert set(row["prior"]) <= set(row["unorientedPrior"])
                assert set(row["priorWithBalances"]) <= set(
                    row["unorientedWithBalances"]
                )
            records.append(row)
        out[h] = records
    return out


def score_multiples(z, readings, guesses):
    """Open the sealed books below. Unmasked outlets report their own observed exits."""
    expected = {}
    menu = z["menu"].tolist()
    block = [a for m in menu for a in (m, 63 ^ m)] + [1 << j for j in range(6)]
    funding = block + [None] + block
    assert len(funding) == 113
    for h in OUTLETS:
        words = local_book(z, h)
        side = z["near"][h].tolist().index(SINK)
        cumulative = np.r_[0, np.cumsum((words & 7) == side)]
        expected[h] = np.diff(cumulative[z["cuts"][:, h]]).tolist()
        for peer in readings[h]:
            v = peer["observer"]
            for code, column in (
                (z["near"][h].tolist().index(v), "heard"),
                (3 + z["priority"][h].tolist().index(v), "paid"),
            ):
                full = np.r_[0, np.cumsum((words & 7) == code)]
                assert np.diff(full[z["cuts"][:, h]]).tolist() == peer[column]
        for k in RECORDED:
            net = sum(p["paid"][k] - p["heard"][k] for p in readings[h])
            assert expected[h][k] == net + int(bool(funding[k] & (1 << (h - 32))))
    by_mask_size = {}
    examples = {}
    all_hidden = {}
    for n in range(1, 7):
        results = {v: Counter() for v in VARIANTS}
        for mask in combinations(OUTLETS, n):
            observers = sorted({p["observer"] for u in mask for p in readings[u]})
            seen = set(OUTLETS) - set(mask)
            for k in RECORDED:
                actual = sum(expected[h][k] for h in mask)
                visible_exits = sum(expected[h][k] for h in seen)
                for v in VARIANTS:
                    options = {0}
                    for h in mask:
                        options = {a + b for a in options for b in guesses[h][k][v]}
                    assert actual in options
                    low, high = min(options), max(options)
                    assert options == set(range(low, high + 1))
                    r = results[v]
                    r["comparisons"] += 1
                    r["exact"] += low == high
                    funded = [h for h in mask if funding[k] & (1 << (h - 32))]
                    r["exactWithHiddenGrant"] += bool(funded) and low == high
                    r["positiveLower"] += low > 0
                    r["maxWidth"] = max(r["maxWidth"], high - low)
                    # Keep an ordinary witness for each mask size, in stable encounter order.
                    if (
                        low == high
                        and low > 0
                        and (v not in examples or str(n) not in examples[v])
                    ):
                        examples.setdefault(v, {})[str(n)] = dict(
                            window=k,
                            hidden=mask,
                            readers=observers,
                            hiddenCount=low,
                            visibleCount=visible_exits,
                            total=visible_exits + low,
                            directlyFundedOnOpening=funded,
                            sealedExitStations=[
                                h for h in mask for _ in range(expected[h][k])
                            ],
                            witnessDoors={
                                str(h): [
                                    dict(
                                        observer=p["observer"],
                                        toHidden=p["paid"][k],
                                        fromHidden=p["heard"][k],
                                        localCutEntries=z["cuts"][
                                            [k, k + 1], p["observer"]
                                        ].tolist(),
                                    )
                                    for p in readings[h]
                                ]
                                for h in mask
                            },
                        )
                    if n == 6:
                        all_hidden.setdefault(str(k), {})[v] = [low, high]
        by_mask_size[str(n)] = {v: dict(r) for v, r in results.items()}
    wrong = Counter()
    for h, peers in readings.items():
        fixed = min(peers, key=lambda p: p["observer"])
        for k in RECORDED:
            wrong["windows"] += 1
            wrong["oneExitRegardlessMisses"] += expected[h][k] != 1
            wrong["oneNeighbourCountMisses"] += expected[h][k] != fixed["heard"][k]
    return dict(
        maskSizes=by_mask_size,
        examples=examples,
        controls=dict(wrong),
        allHiddenBounds=all_hidden,
    )


def score_markers(z, readings):
    checked = multi = 0
    example = None
    neutral_examples = 0
    for h in OUTLETS:
        paid = local_book(z, h)
        ops = paid & 7
        outlet = z["near"][h].tolist().index(SINK)
        counts = np.r_[0, np.cumsum(ops == outlet)]
        for peer in sorted(readings[h], key=lambda x: x["observer"]):
            marks = peer["marks"]
            slots = np.flatnonzero(ops == z["near"][h].tolist().index(peer["observer"]))
            issue = [int(slots[m["ordinal"] - 1]) for m in marks]
            assert np.all(np.diff(issue) > 0)
            assert all(
                m["mask"] == int(paid[q] >> 3)
                for q, m in zip(issue, marks, strict=True)
            )
            # Distinct marker issues bracket actual issuer-local entries. No collector is a marker.
            for i, j in combinations(range(len(marks)), 2):
                diff = marks[j]["ordinal"] - marks[i]["ordinal"]
                native = int(counts[issue[j]] - counts[issue[i] + 1])
                assert native == diff
                checked += 1
                multi += diff > 1
                if example is None and diff >= 3:
                    where = [
                        k + 1
                        for k in range(issue[i] + 1, issue[j])
                        if int(ops[k]) == outlet
                    ]
                    example = dict(
                        covered=h,
                        observer=peer["observer"],
                        markerStart=marks[i],
                        markerEnd=marks[j],
                        payerEntries=[issue[i] + 1, issue[j] + 1],
                        hiddenExits=diff,
                        sealedExitEntries=where,
                    )
            neutral_examples += len(marks)
    return dict(
        verifiedPairs=checked,
        atLeastTwoExits=multi,
        markerReceipts=neutral_examples,
        example=example,
    )


def run():
    result = {}
    for phase in range(2):
        archive = DATA / f"phase-{phase}-books.npz"
        with np.load(archive, allow_pickle=False) as z:
            readers = visible(z)
            blind = decode(readers, None)
            guesses = decode(readers, z["near"])
            for h in OUTLETS:
                assert all(
                    all(row[name] == other[name] for name in row)
                    for row, other in zip(blind[h], guesses[h], strict=True)
                )
            masked = score_multiples(z, readers, guesses)
            result[str(phase)] = dict(
                sourceSHA256=sha256(archive.read_bytes()).hexdigest(),
                windows=len(RECORDED),
                **masked,
                markers=score_markers(z, readers),
            )
    rival = json.loads((DATA / "unknown-grant.json").read_bytes())
    assert rival["hidden"] == 35 and rival["trueCounts"] == [2, 3]
    assert len(rival["identicalWorkingBooks"]) == 37 and rival["workingContacts"] == 36
    result["indistinguishable"] = recheck(rival)
    return result


def replay(data):
    markers = data["0"]["markers"]
    chosen = markers["example"]
    h, v = chosen["covered"], chosen["observer"]
    a, b = (chosen[key] for key in ("markerStart", "markerEnd"))
    count = chosen["hiddenExits"]
    sealed = chosen["sealedExitEntries"]
    two = data["1"]["examples"]["prior"]["2"]
    five = data["1"]["examples"]["priorWithBalances"]["5"]
    rival = data["indistinguishable"]
    extra = rival["addedExit"]
    captures = json.loads(
        (
            HERE.parent / "particle_identification/outlets/three_captures/readings.json"
        ).read_text()
    )["1841/0/0"]

    hidden = json.loads(
        (
            HERE.parent
            / "particle_identification/outlets/three_captures/hidden/readings.json"
        ).read_bytes()
    )
    confirmation = hidden["confirmations"]["1841/0/0"]

    def frame(label, substrate, observer, clock, reading, *values):
        return dict(
            label=label,
            substrate=substrate,
            observer=observer,
            clock=clock,
            reading=reading,
            values=[dict(label=name, value=str(value)) for name, value in values],
        )

    def listed(entries):
        return ", ".join(map(str, entries))

    return dict(
        id="outlet-gates",
        title="Can one neighbour count unseen collection events?",
        rows=["OW-08", "OW-09", "OW-18", "OW-24", "OW-25"],
        preparation="Use both released Level 0 collection banks. Cover the outlet books. First use one working neighbour’s own incoming tickets, then apply the original exposure cuts with between one and six outlets hidden. The last three frames use a separate three-source experiment on complete Level 202.",
        scope="Counts exits at a covered station between identified payments, or bounds the common-window total. The experiment supplies the reciprocal contact chart and cyclic service. Identifying parent and daughter species and measuring their charge and energy require independent observations.",
        frames=[
            frame(
                "Start on a real receipt",
                f"Covered station {h} pays its working neighbour {v}. The neighbour can start counting on this receipt alone.",
                f"Station {v}",
                f"Credit {a['credit']} · entry {a['entry']}",
                "The receipt identifies its corresponding payer-side issue. That issue opens the comparison.",
                ("Door ordinal", a["ordinal"]),
                ("Incoming mask", a["mask"]),
            ),
            frame(
                "Stop on the same working door",
                f"The same station pays {v} again on the same working door. Each full turn of the payer’s hand includes exactly one collector debit.",
                f"Station {v}",
                f"Credit {b['credit']} · entry {b['entry']}",
                f"The ordinal rose from {a['ordinal']} to {b['ordinal']}. The neighbour predicts exactly {count} exits in the covered payer’s local book between the two matching issues.",
                ("Opening ordinal", a["ordinal"]),
                ("Closing ordinal", b["ordinal"]),
                ("Predicted exits", count),
            ),
            frame(
                "Open the outlet book",
                f"The sealed book at station {h} can now be read independently.",
                f"Station {h}",
                f"Compare payer entries {chosen['payerEntries'][0]} and {chosen['payerEntries'][1]}",
                "The intervening collector debits confirm the prediction. Private funding amounts, an exit cap and a common scheduler time were unnecessary.",
                ("Sealed collector entries", listed(sealed)),
                ("Counted exits", len(sealed)),
            ),
            frame(
                "Use a common exposure instead",
                "Two outlet journals are covered. Four visible neighbours retain their earlier receipts and then report how often each covered station paid them.",
                "Stations " + listed(two["readers"]),
                f"Second opening · exposure {two['window']}",
                "The cyclic service and mounted door order fix the hidden count even though both covered stations were directly funded. The decoder had no access to that funding.",
                ("Covered stations", listed(two["hidden"])),
                ("Hidden exits", two["hiddenCount"]),
                ("Visible exits", two["visibleCount"]),
                ("Total", two["total"]),
            ),
            frame(
                "Cover five of the six outlets",
                "The remaining outlet records no exit. The neighbours add their issues to the hidden stations and use equal holdings at the two exposure cuts.",
                "Working neighbours " + listed(five["readers"]),
                f"Second opening · exposure {five['window']}",
                "The sealed receipts confirm the two inferred exits. The concealed local grant and the two collecting stations are different addresses.",
                ("Sealed funded station", listed(five["directlyFundedOnOpening"])),
                ("Sealed exit stations", listed(five["sealedExitStations"])),
                ("Visible exits", five["visibleCount"]),
                ("Total inferred", five["total"]),
            ),
            frame(
                "When the books cannot decide",
                "Two separate native controls fund 33 and 34 together. Only the second also funds covered station 35. Its extra unit goes straight to the collector.",
                "All other 37 working observers",
                f"Sealed station 35 · credit {extra['credit']}, entry {extra['entry']}",
                "Every other working book and both designated readers’ reports agree. An arbitrary exposure can retain a genuine two-versus-three ambiguity.",
                ("Working transfers", rival["workingPayments"]),
                ("Uncovered histories agreeing", rival["unmaskedObservers"]),
                ("Actual exit counts", listed(rival["counts"])),
            ),
            frame(
                "Follow one original to three traps",
                "On a separate prepared complete Level 202 sphere, source 335 and two auxiliaries each send one spendable unit. Relay 328 writes an original when two labels meet.",
                "Task witnesses " + listed(captures["witnesses"]),
                "Each witness’s first receipt",
                "All three tasks succeed with the same source original. Removing either auxiliary removes precisely its corresponding deposit, even with the source label muted.",
                ("Original writer and credit", listed(captures["original"])),
                ("Traps after source alone", listed(captures["subsets"]["1"])),
                ("Traps after auxiliaries alone", listed(captures["subsets"]["6"])),
            ),
            frame(
                "Read the hub to distinguish two launches",
                "Send all three units together, then repeat with the tagged unit alone through clearance before the other two. All three traps and all three task witnesses report the same paid words across these trials.",
                "Observer 1841",
                "First debit on local credit "
                + listed(captures["firstHubPaymentCredit"]),
                "The first-debit clock separates the exposures. Three detectors authenticate the same original in both. Assigning the parent’s work to a unique deposit is possible on the parent-first exposure.",
                (
                    "Possible parent traps together",
                    listed(captures["possibleParentCapture"]["7"]),
                ),
                (
                    "Possible parent traps with parent first",
                    listed(captures["possibleParentCapture"]["parentFirst"]),
                ),
            ),
            frame(
                "Predict the covered third deposit",
                "Seal 272’s task book. The other two witnesses read the original from 328 on their own first receipts. Independently vary all thirteen release orders.",
                "Visible witnesses " + listed(confirmation["visibleWitnesses"]),
                "First work receipt at each witness. Unseal only after the forecast.",
                "Whenever both carry 328’s original, the covered trap paid its task. If the parent came late the visible journals can match the parent-deleted trial exactly. A second grant at the hidden trap produces a positive payment in either case.",
                (
                    "Correct positive forecasts",
                    hidden["comparisons"]["positiveForecasts"],
                ),
                (
                    "Late-parent trials matching a two-deposit control",
                    hidden["comparisons"]["indistinguishableLatePairs"],
                ),
                (
                    "Confirmation payee, empty / filled",
                    listed(
                        [
                            confirmation["secondPayeeWhenEmpty"],
                            confirmation["secondPayeeWhenFilled"],
                        ]
                    ),
                ),
            ),
        ],
    )


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--record", action="store_true")
    save = args.parse_args().record
    data = run()
    raw = json.dumps(data, indent=2) + "\n"
    public = json.dumps(replay(data), ensure_ascii=False, indent=2) + "\n"
    dst = HERE / "readings.json"
    cards = HERE / "replay.json"
    if save:
        dst.write_text(raw)
        cards.write_text(public)
    else:
        assert dst.read_text() == raw and cards.read_text() == public
    for k in ("0", "1"):
        print(k, data[k]["markers"], data[k]["controls"], data[k]["maskSizes"]["6"])
