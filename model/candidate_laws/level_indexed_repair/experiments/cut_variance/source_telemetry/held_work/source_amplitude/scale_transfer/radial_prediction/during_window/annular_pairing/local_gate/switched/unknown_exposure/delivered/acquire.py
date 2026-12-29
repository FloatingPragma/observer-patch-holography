"""Deliver the aperture reading through native three-door payments."""

from argparse import ArgumentParser
from array import array
from collections import Counter
from itertools import islice
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from tree import RECEIVER, SEAL, TOTAL, wiring  # noqa: E402
from cases import cases, callers  # noqa: E402

previous = run_path(str(HERE.parent / "mark.py"))
native, radial = previous["native"], previous["radial"]
take = native["advance"]
pay = native["pay"]
point = native["checkpoint"]
since = native["since"]
DONORS = (0, 2, 4, 6, 26, 30, 62, 64)


def funding(raw):
    # Reconstruct the already registered twelve admissions and their original order.
    donors = []
    for h in DONORS:
        segment = bytes.fromhex(raw.get(str(h), ""))
        n = sum(1 if (w & 7) < 3 else -1 for w in segment)
        assert n >= 0
        donors.extend([h] * n)
    return donors


def deliver(bank, rig, inputs, mode):
    parent, slots, size, order = rig
    # This mounted grant starts the response window in each local book.
    # Power covers every source with at most twelve early units.
    power = {h: 3 * (SEAL * size[h] + TOTAL) for h in order}
    power[RECEIVER] = 7
    take(bank, power, limit=0)
    origin = point(bank)
    for h, n in power.items():
        assert bank.funding_log[h, int(origin[h])][-1] == n
    for h in order:
        accepted = sum((w & 7) in slots[h] for w in bank.words(h)[origin[h] :].tolist())
        if h in inputs and not (mode == "missing45" and h == 45):
            # Only this catcher's two original grant marks and local bytes are read.
            left, right = inputs[h]
            local = bank.words(h)[left:right].tolist()
            assert all((w & 7) >= 3 for w in local)
            accepted += SEAL + (0 if mode == "fixed" else len(local))
        pay(bank, array("i", [h]) * (3 * accepted))
    before_close = point(bank)
    end_credit = int(bank.credit[RECEIVER])
    take(bank, {RECEIVER: 11}, limit=0)
    assert bank.funding_log[RECEIVER, int(before_close[RECEIVER])][-1] == 11
    words = since(bank, origin)
    root = bytes.fromhex(words[str(RECEIVER)])
    assert all((w & 7) in slots[RECEIVER] for w in root)
    return dict(
        words=words,
        receiverVersions=[int(origin[RECEIVER]), int(before_close[RECEIVER])],
        receiverCredits=[end_credit - len(root), end_credit],
    )


def trial(base, region, gates, early, late, raw, rig, mode):
    power = Counter({h: 3 * (SEAL * n + TOTAL) for h, n in rig[2].items()})
    power[RECEIVER] += 25
    power.update(early + late + list(callers))
    power.update({h: 5 for h in gates})
    bank = radial["reserve"](base, power)
    take(bank, {h: 2 for h in gates}, limit=0)
    orig = point(bank)
    earned = native["cohort"](bank, region, early)
    assert since(bank, orig) == raw["early"]
    take(bank, {h: 3 for h in gates}, limit=0)
    closing = point(bank)
    positions = {h: (int(orig[h]), int(closing[h])) for h in gates}
    for h, (left, right) in positions.items():
        stamps = bank.funding_log[h, left]
        assert 2 in stamps and bank.funding_log[h, right][-1] == 3
    if mode != "after":
        result = deliver(bank, rig, positions, mode)
    start = point(bank)
    take(bank, callers, limit=0)
    probe = []
    for h in callers:
        pay(bank, array("i", [h]))
        if h == RECEIVER:
            assert bank.funding_log[h, int(start[h])][-1] == 1
            probe = [int(bank.credit[h]), int(bank.debit[h]), int(bank.words(h)[-1])]
    assert since(bank, start) == raw["probes"]
    # Every mounted turn has restored its ready door. Replay the complete
    # original late and task episodes even when the report precedes the probes.
    start = point(bank)
    earned.update(native["cohort"](bank, region, late))
    assert since(bank, start) == raw["late"] and earned.total() == TOTAL
    start = point(bank)
    for h, n in sorted(earned.items()):
        pay(bank, array("i", [h]) * n)
    assert since(bank, start) == raw["tasks"]
    if mode == "after":
        result = deliver(bank, rig, positions, mode)
    # A fixed funded mark opens a direct work assay after all four science
    # stages. The spend controller sees only local payment eligibility.
    take(bank, {RECEIVER: 5}, limit=0)
    opened = point(bank)
    assert bank.funding_log[RECEIVER, int(opened[RECEIVER])][-1] == 5
    usable = 0
    for _ in range(185):
        allowed = min(3, max(0, int(bank.stock[RECEIVER]) - 1))
        pay(bank, array("i", [RECEIVER]) * allowed)
        usable += allowed
    assert int(bank.stock[RECEIVER]) == 1
    work = since(bank, opened)
    closed = point(bank)
    take(bank, {RECEIVER: 2}, limit=0)
    assert bank.funding_log[RECEIVER, int(closed[RECEIVER])][-1] == 2
    result["work"] = dict(
        words=work,
        versions=[int(opened[RECEIVER]), int(closed[RECEIVER])],
        paid=usable,
        credit=int(bank.credit[RECEIVER]),
    )
    assert not bank.remaining
    result["probe43"] = probe
    return result


def run(limit=None):
    out = {}
    old_seed = old_mask = None
    fixed_tree = None
    for key, sites, cuts, gates, prior, start, raw in islice(cases(), limit):
        seed, mask, arm = key.split("/")
        if seed != old_seed:
            cold = radial["Settlement"](
                radial["prepare"](202, seed=int(seed), stock=4, reverse_priority=True)
            ).advance()
            rig = wiring(sites, gates)
            current = [(h, rig[0][h], rig[2][h]) for h in rig[3]]
            if fixed_tree is not None:
                assert current == fixed_tree
            fixed_tree = current
            old_seed, old_mask = seed, None
        if mask != old_mask:
            base = radial["settle"](
                cold,
                [
                    pair[(int(mask) >> i) & 1]
                    for i, pair in enumerate(radial["switches"](cold))
                ],
            )
            assert since(base, point(cold)) == prior
            old_mask = mask
        early, late = funding(raw["early"]), funding(raw["late"])
        assert len(early) + len(late) == TOTAL
        modes = ["before"]
        if seed == "1505" or key in (
            "1504/4/baseline",
            "1504/4/coreReversed",
            "1500/11/bothReversed",
        ):
            modes.append("after")
        if key in (
            "1504/4/baseline",
            "1504/4/coreReversed",
            "1500/11/bothReversed",
            "1505/7/balanced",
        ):
            modes.extend(["missing45", "fixed"])
        out[key] = {
            mode: trial(base, cuts[8][0], gates, early, late, raw, rig, mode)
            for mode in modes
        }
        if mask == "15" and arm in ("bothReversed", "opposed"):
            print(seed, "complete", flush=True)
    return out


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    ap.add_argument(
        "--first", action="store_true", help="Smoke-test the first acquired case"
    )
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    raw = run(1 if args.first else None)
    data = json.dumps(raw, sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "reports.json.gz"
    if args.first:
        print(next(iter(raw.values()))["before"]["receiverCredits"], flush=True)
    else:
        if args.record:
            dst.write_bytes(gzip.compress(data, mtime=0))
        assert gzip.decompress(dst.read_bytes()) == data
        print(len(raw), "source preparations and controls reproduced.")
