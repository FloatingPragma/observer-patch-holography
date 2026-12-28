"""Check the information in Ada and Bea's two delivered pages, up to final echo."""

import argparse
from collections import Counter, defaultdict
from copy import deepcopy
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import detector as lab  # noqa: E402

DONOR = 25531
TARGET = 25524
STAMPS = ("AdaReleaseCredit", "BeaCredit", "AdaReturnCredit")


def require(ok, label):
    if not ok:
        raise ValueError(label)


def make_frame(shots, peers):
    """Rebuild both copies of each deposit in detector.publish's public frame."""
    deposits = {p: [] for p in peers}
    for shot in shots:
        require(shot["admitted"], "Unexpected missing receipt")
        r = shot["receipt"]
        deposits[r[2]].append(r)
    return lab.encode({lab.GATE: shots, **deposits})


def public(row, peers):
    shots = row["shots"]
    times = []
    for i, name in enumerate(("agreementBeforeNextLaunch", "mail"), 1):
        raw = make_frame(shots[:i], peers)
        require(sha256(raw).hexdigest() == row[name]["frameSHA256"], name)
        times.append([row[name][k] for k in STAMPS])
    # Use the gate's lossless representation after checking the payee copies.
    # No appointment, grant count, routing trace or digest goes to the decoder.
    return {"shots": shots, "localCredits": times}


def shorten(view):
    short = deepcopy(view)
    stamp = short["shots"][1]["receipt"].pop()
    return short, stamp


def empirical_tv(left, right):
    a, b = (Counter(map(lab.encode, side)) for side in (left, right))
    require(a.total() == b.total(), "Unequal schedules")
    return Fraction(sum((a - b).values()), a.total())


def first_page(view):
    return lab.encode([view["shots"][0], view["localCredits"][0]])


def calibrate(training):
    offsets = defaultdict(set)
    for view in training:
        _, _, payee, debit, stamp = view["shots"][1]["receipt"]
        offsets[payee].add(stamp - debit // 3)
    require(all(len(v) == 1 for v in offsets.values()), "Ambiguous calibration")
    return {p: next(iter(v)) for p, v in offsets.items()}


def restore(short, offsets, bit=None):
    result = deepcopy(short)
    r = result["shots"][1]["receipt"]
    payee, debit = r[-2:]
    predicted = debit // 3 + offsets[payee]
    if bit is not None and predicted % 2 != bit:
        predicted += 1
    r.append(predicted)
    return result


def run():
    peers = [int(i) for i in lab.prepare(5, 3).near[lab.GATE]]
    arms = [
        [public(row, peers) for row in lab.records(donor=d) if row["mode"] == "early"]
        for d in (None, DONOR)
    ]
    base, turned = arms
    require(len(base) == len(turned) == 81, "Incomplete census")
    reduced = [[shorten(v)[0] for v in arm] for arm in arms]
    require(reduced[0] == reduced[1], "Another delivered field changes")
    prefixes = sorted(set(map(first_page, base)))
    require(len(prefixes) == 9, "Unexpected first-page menu")
    outcomes = []
    for prefix in prefixes:
        train = [v for v in base if first_page(v) != prefix]
        require(len(train) == 72, "Training overlap")
        offsets = calibrate(train)
        for arm, records in enumerate(arms):
            for v in records:
                if first_page(v) != prefix:
                    continue
                short, stamp = shorten(v)
                _, door, payee, debit = short["shots"][1]["receipt"]
                bit = stamp % 2 if payee == TARGET else None
                rebuilt = restore(short, offsets, bit)
                require(rebuilt == v, "Credit not recovered")
                require(
                    make_frame(rebuilt["shots"], peers)
                    == make_frame(v["shots"], peers),
                    "Copy not recovered",
                )
                outcomes.append(
                    dict(
                        firstPageClass=prefixes.index(prefix),
                        donorOn=bool(arm),
                        secondDoor=door,
                        secondPayee=payee,
                        gateDebit=debit,
                        readCredit=stamp,
                        calibratedOffsets=offsets,
                        noBitCredit=restore(short, offsets)["shots"][1]["receipt"][-1],
                        extraBit=bit,
                        restoredCredit=rebuilt["shots"][1]["receipt"][-1],
                    )
                )
    require(len(outcomes) == 162, "Coverage")
    for x, y in zip(base, turned, strict=True):
        p, _, s = x["shots"][1]["receipt"][-3:]
        require(y["shots"][1]["receipt"][-1] == s + (p == TARGET), "Arm change")
    full = empirical_tv(*arms)
    compact = empirical_tv(*reduced)
    require(full == Fraction(4, 9) and compact == 0, "Unexpected separation")
    require(
        all(v["localCredits"] == [[7, 10, 8], [9, 11, 10]] for a in arms for v in a),
        "Changed delivery exposure",
    )
    require(
        sum(v["noBitCredit"] != v["readCredit"] for v in outcomes) == 36,
        "Changed calibration control",
    )
    require(
        all(v["calibratedOffsets"] == {25524: 7, 25574: 7, 25592: 5} for v in outcomes),
        "Different calibration in one fold",
    )
    return dict(
        preparation="Whole Level 5, placement 3, early mail, no turn or one funded turn",
        donor=DONOR,
        deliveryOrder=STAMPS,
        commonDeliveryCredits=base[0]["localCredits"],
        uniqueDeliveryPatterns=len(
            {lab.encode(v["localCredits"]) for a in arms for v in a}
        ),
        firstPageClasses=len(prefixes),
        checkedFrames=2 * len(outcomes),
        fullTV=str(full),
        shortenedTV=str(compact),
        minimaxTV=str(full / 2),
        equalPriorDonorDecisionError=dict(
            full=str((1 - full) / 2), short=str((1 - compact) / 2)
        ),
        parityRestored=len(outcomes),
        ordinaryDecoderMisses=sum(
            v["noBitCredit"] != v["readCredit"] for v in outcomes
        ),
        firstPages=[json.loads(p) for p in prefixes],
        sampleAtAppointment40=[a[40] for a in arms],
        comparisons=outcomes,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    path = HERE / "results.json"
    args = parser.parse_args()
    result = run()
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.verify:
        require(path.read_text() == text, "Receipt drift")
    else:
        path.write_text(text)
    print(
        {
            k: v
            for k, v in result.items()
            if k not in ("comparisons", "firstPages", "sampleAtAppointment40")
        }
    )
