"""Predict every local occupation and paid door of the four-unit exposures."""

from collections import Counter, defaultdict
from itertools import combinations
import argparse
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
TRAINING = HERE.parent / "three_source"
SITES = range(38)
COLLECTORS = range(32, 38)
SINK = 40


def read(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def prior_hands(seed):
    # Use only opening profiles, their one-unit successors and source-0
    # diagnostic readings. No multiple-unit outcome enters the calibration.
    phase_book = read(TRAINING / f"census-{seed}.json.gz")["entries"]
    probes = read(TRAINING / f"probes-{seed}.json.gz")["traces"]
    witness = read(TRAINING / f"held-{seed}.json")["witness"]
    trace = tuple(witness["clockIncrements"])
    (pre,) = [
        (i, j)
        for i, j, sequence in probes
        if tuple(n for _, n in sequence[:16]) == trace
    ]
    assert list(pre) == witness["phase"]
    (position,) = [start for i, j, start, *_ in phase_book if (i, j) == pre]
    old = position
    single = {start: after for _, _, start, after, _, _ in phase_book}
    for _ in trace:
        position = single[position]
    return tuple(bytes.fromhex(position)), tuple(bytes.fromhex(old))


def service(held, hand, incoming):
    """An input bit is a paid, distinguishable door in the previous intake."""
    n = held + len(incoming)
    assert len(set(incoming)) == len(incoming) and 0 <= n <= 4
    paid = min(3, n)
    issues = tuple((hand + k) % 3 for k in range(paid))
    return n - paid, (hand + paid) % 3, issues


def isometry():
    # Distinct ideal number kets, rotor kets, and classical report kets form
    # orthonormal bases. Thus checking injectivity proves V*V = I exactly.
    outputs = set()
    occupations_only = Counter()
    sectors = Counter()
    for hand in range(3):
        for n in range(5):
            for count in range(min(n, 3) + 1):
                for ports in combinations(range(3), count):
                    held = n - count
                    remain, end, issues = service(held, hand, ports)
                    occupation = tuple(int(j in issues) for j in range(3))
                    output = remain, end, occupation, ports
                    assert output not in outputs
                    outputs.add(output)
                    paid = sum(occupation)
                    inverse = (remain + paid - len(ports), (end - paid) % 3, ports)
                    assert inverse == (held, hand, ports)
                    assert remain + paid == n
                    sectors[n] += 1
                    occupations_only[output[:3]] += 1
    assert sum(sectors.values()) == len(outputs)
    return dict(
        sectors=dict(sorted(sectors.items())),
        taggedBasis=len(outputs),
        erasingIncomingDoors=len(occupations_only),
        largestErasedClass=max(occupations_only.values()),
    )


def predict(near, priorities, hand, plan, lane):
    # Each service reads only a site's own open balance and paid arrivals.
    # For chronological predictions the native two lanes alternate. The
    # loop counter is scheduling bookkeeping and is never a detector date.
    held = Counter(plan)
    pending = {u: () for u in SITES}
    words = {u: [] for u in SITES}
    exit_counts = Counter()
    cuts = Counter()
    groups = defaultdict(list)
    directions = Counter()
    received = Counter()
    hand = list(hand)
    while sum(held.values()) + sum(len(p) for p in pending.values()):
        arriving = defaultdict(list)
        for u in SITES[lane::2]:
            ports = pending[u]
            pending[u] = ()
            if not ports and not held[u]:
                continue
            before_hand, before_held = hand[u], held[u]
            held[u], hand[u], issues = service(held[u], hand[u], ports)
            cuts[len(issues)] += 1
            count_before = len(words[u])
            for s in issues:
                v = near[u][s]
                words[u].append(s)
                directions[u, s] += 1
                if v == SINK:
                    exit_counts[u] += 1
                else:
                    arriving[v].append(u)
            groups[before_hand, before_held, len(ports), tuple(issues)].append(
                (u, ports, received[u], count_before + 1)
            )
        for v, senders in arriving.items():
            slots = tuple(sorted(priorities[v].index(u) for u in senders))
            assert not pending[v] and len(set(slots)) == len(senders)
            pending[v] = slots
            received[v] += len(slots)
            words[v].extend(3 + j for j in slots)
        assert sum(held.values()) + sum(len(p) for p in pending.values()) + sum(
            exit_counts.values()
        ) == len(plan)
        lane = 1 - lane
    assert sum(exit_counts.values()) == len(plan)
    return words, [exit_counts[u] for u in COLLECTORS], cuts, directions, groups


def compare(arm):
    local = {int(u): d for u, d in arm["books"].items()}
    assert set(local) == set(SITES)
    near = {u: d["near"] for u, d in local.items()}
    priority = {u: d["priority"] for u, d in local.items()}
    observed = {u: [b & 7 for b in bytes.fromhex(d["words"])] for u, d in local.items()}
    calibrated, stale = prior_hands(arm["seed"])
    hands = tuple((local[u]["lastPaid"] + 1) % 3 for u in SITES)
    assert hands == calibrated and arm["sink"] == SINK
    target = Counter((u, w) for u, ops in observed.items() for w in ops if w < 3)
    observed_exits = [
        sum(n for (v, s), n in target.items() if v == u and near[u][s] == SINK)
        for u in COLLECTORS
    ]
    schedules = {}
    main = None
    for lane in (0, 1):
        words, exits, cuts, directions, groups = predict(
            near, priority, hands, arm["plan"], lane
        )
        assert directions == target and exits == observed_exits
        archives = sum(len(v) for v in observed.values())
        discrepancies = {
            u: sum(a != b for a, b in zip(words[u], observed[u], strict=True))
            for u in SITES
        }
        schedules[lane] = sum(discrepancies.values())
        if lane == 0:
            assert words == observed
            main = lane, cuts, groups
    assert main is not None
    lane, cuts, groups = main
    _, stale_exits, _, stale_dirs, _ = predict(near, priority, stale, arm["plan"], lane)
    assert stale_exits != observed_exits and observed_exits == arm["outletCounts"]
    # Find two measured services at one physical station with the same
    # initial hand, number present, and issue word but a different inlet.
    examples = []
    for (h, m, n, issues), items in groups.items():
        for (u, ports, cr, e), (v, other, other_cr, other_e) in combinations(items, 2):
            if u != v or ports == other:
                continue
            start = local[u]["credit"] + local[u]["debit"]
            examples.append(
                dict(
                    site=u,
                    hand=h,
                    previousHold=m,
                    offeredCount=n,
                    incomingSlots=[list(ports), list(other)],
                    outgoingSides=list(issues),
                    credits=[local[u]["credit"] + cr, local[u]["credit"] + other_cr],
                    firstDebitEntries=[start + e, start + other_e],
                )
            )
    assert examples
    example = min(
        examples, key=lambda v: (-v["offeredCount"], v["site"], v["firstDebitEntries"])
    )
    return dict(
        seed=arm["seed"],
        plan=arm["plan"],
        events=archives,
        issues=sum(target.values()),
        workingReceipts=archives - sum(target.values()),
        outputs=observed_exits,
        matchedFirstLanes=[k for k, n in schedules.items() if not n],
        opcodeDisagreementsByFirstLane=schedules,
        occupiedServices=dict(sorted(cuts.items())),
        staleOutputs=stale_exits,
        staleDirectedCountL1=sum(
            abs(target[k] - stale_dirs[k]) for k in target.keys() | stale_dirs.keys()
        ),
        differingBranchExample=example,
    )


def check_openings():
    # This calibration reads the engineering lane only after replaying the
    # prior history; it never inspects any held exposure.
    import sys

    sys.path.insert(0, str(TRAINING))
    from acquire import cold_bank, settle, reserve, advance_reserved

    for seed in (1879, 1901):
        witness = read(TRAINING / f"held-{seed}.json")["witness"]
        bank = settle(cold_bank(seed), dict(enumerate(witness["phase"])))
        opening = reserve(bank, [0] * 16)
        for tick in witness["clockIncrements"]:
            before = int(opening.credit[0])
            advance_reserved(opening, [0])
            assert int(opening.credit[0]) - before == tick
        assert (
            int(opening.credit[0]) == witness["afterProbeCredit"]
            and int(opening.progress[0]) % 2 == 0
        )


def report(path):
    source = read(path)
    arms = source if isinstance(source, list) else source["arms"]
    return dict(basis=isometry(), arms=[compare(a) for a in arms])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=HERE / "records.json.gz")
    parser.add_argument("--record", action="store_true")
    parser.add_argument(
        "--verify-opening",
        action="store_true",
        help="Also replay the two preflight scheduling and source calibrations with the native kernel",
    )
    args = parser.parse_args()
    if args.verify_opening:
        check_openings()
    result = report(args.source)
    text = json.dumps(result, indent=2) + "\n"
    target = HERE / "occupation.json"
    if args.record:
        target.write_text(text)
    else:
        assert json.loads(target.read_text()) == json.loads(text)
    for a in result["arms"]:
        print(a)
    print(result["basis"])
