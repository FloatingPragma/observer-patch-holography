"""Clear the original marked preparations and follow three ordinary free grants."""

from argparse import ArgumentParser
from array import array
from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
mark = run_path(str(HERE.parent / "mark.py"))
radial, native = mark["radial"], mark["native"]
checkpoint, since, advance, pay = (
    native[n] for n in ("checkpoint", "since", "advance", "pay")
)
READERS = (0, 43)
LAUNCHES = (43, 0, 43)
PHYSICAL = ("stock", "hand", "sent", "debit", "credit", "mask")
MEMORY = ("known", "page", "offer", "ack", "direct", "first")


def quotas(words, donors):
    result = []
    for h in donors:
        count = sum(1 if (w & 7) < 3 else -1 for w in words.get(h, b""))
        assert count >= 0
        result.extend([h] * count)
    return result


def pair_frames(bank, initial):
    frames = {}
    for i, h in enumerate(READERS):
        start, credit = initial[i]
        frames[str(h)] = dict(
            startVersion=start,
            startCredit=credit,
            words=bank.words(h)[start:].tobytes().hex(),
            peer=bank.front[i, credit : int(bank.credit[h])].tolist(),
        )
    return frames


def clocks(bank):
    return [(int(bank.credit[h] + bank.debit[h]), int(bank.credit[h])) for h in READERS]


def collect():
    previous = None
    seed_previous = None
    data = {}
    metadata = {}
    inquiries = {}
    ask = run_path(str(HERE / "inquiry.py"))["inquiry"]
    receipts = mark["reader"]["load"](HERE.parent / "marks.json.gz")["marks"]
    for key, _, cuts, gates, prior, _, raw in mark["cases"]():
        seed, mask, arm = key.split("/")
        if seed != seed_previous:
            opening = replace(
                radial["prepare"](202, seed=int(seed), stock=4, reverse_priority=True),
                bea=43,
            )
            cold = radial["Settlement"](opening).advance()
            seed_previous = seed
            working = np.flatnonzero(cold.a.active)
            link_map = {
                int(h): [int(v) for v in cold.near[h] if v != cold.a.sink]
                for h in working
            }

        if (seed, mask) != previous:
            base = radial["settle"](
                cold,
                [
                    pair[(int(mask) >> j) & 1]
                    for j, pair in enumerate(radial["switches"](cold))
                ],
            )
            assert since(base, checkpoint(cold)) == prior
            previous = (seed, mask)
            ref_end = ref_flights = None
        donors = (0, 2, 4, 6, *sorted(cuts[8][0] - cuts[7][0])[:4])
        early, late = [
            quotas(mark["reader"]["book"](raw[s]), donors) for s in ("early", "late")
        ]
        assert len(early) + len(late) == 12
        bank = radial["reserve"](
            base,
            Counter(early + late + list(mark["callers"]) + list(LAUNCHES))
            + Counter({h: 5 for h in gates}),
        )

        def admitted(amount):
            advance(bank, {h: amount for h in gates}, limit=0)
            return checkpoint(bank)

        first = admitted(2)
        earned = native["cohort"](bank, cuts[8][0], early)
        assert since(bank, first) == raw["early"]
        last = admitted(3)
        assert [[int(first[h]), int(last[h])] for h in gates] == receipts[key]
        advance(bank, mark["callers"], limit=0)
        for h in mark["callers"]:
            pay(bank, array("i", [h]))
        assert since(bank, last) == raw["probes"]
        checkpoint_probes = checkpoint(bank)
        earned.update(native["cohort"](bank, cuts[8][0], late))
        assert since(bank, checkpoint_probes) == raw["late"]
        before_tasks = checkpoint(bank)
        for h, n in sorted(earned.items()):
            pay(bank, array("i", [h]) * n)
        assert since(bank, before_tasks) == raw["tasks"] and bank.remaining == Counter(
            LAUNCHES
        )
        before_clear = clocks(bank)
        advance(bank)
        assert bank.settled and np.all(bank.stock[bank.a.active] == 1)
        clearing = pair_frames(bank, before_clear)
        assert all(
            int(bank.credit[h] + bank.debit[h]) != version
            for h, version in bank.funding_log
        )
        if seed == "1505":
            inquiries[key] = {
                "full": ask(radial, native, bank, False),
                "skip": ask(radial, native, bank, True),
            }
        phase = int(bank.progress[0] % 2)
        diffs = {}
        if ref_end is None:
            ref_end = {n: getattr(bank, n).copy() for n in PHYSICAL + MEMORY}
            ref_flights = []
            metadata[seed + "/" + mask] = dict(
                firstArm=arm,
                known=bank.known.tolist(),
                sites=link_map
                if not any(z.startswith(seed + "/") for z in metadata)
                else None,
            )
        for field in PHYSICAL:
            assert np.array_equal(ref_end[field], getattr(bank, field)), (key, field)
        for field in MEMORY:
            v = getattr(bank, field)
            delta = np.flatnonzero(
                (v != ref_end[field]).reshape(v.shape[0], -1).any(axis=1)
            )
            if len(delta):
                diffs[field] = delta.tolist()
        changes = [[h, *bank.known[h].tolist()] for h in diffs.get("known", [])]
        metadata[seed + "/" + mask].setdefault("changes", {})[arm] = changes
        flights = []
        for j, h in enumerate(LAUNCHES):
            before = clocks(bank)
            pos = checkpoint(bank)
            advance(bank, [h])
            assert bank.settled
            words = since(bank, pos)
            frames = pair_frames(bank, before)
            if j == len(ref_flights):
                ref_flights.append(words)
            assert words == ref_flights[j], (key, h)
            flights.append(
                dict(
                    issues=sum(
                        1
                        for w in mark["reader"]["book"](words).values()
                        for v in w
                        if (v & 7) < 3
                    ),
                    frames=frames,
                )
            )
        assert not bank.remaining
        data[key] = dict(
            current=len(early) - 6,
            phase=phase,
            differences=diffs,
            clearing=clearing,
            flights=flights,
        )
    return data, metadata, inquiries


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    for name, data in zip(
        ("clocks.json.gz", "mark-map.json.gz", "inquiry.json.gz"),
        collect(),
        strict=True,
    ):
        payload = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        f = HERE / name
        if args.record:
            f.write_bytes(gzip.compress(payload, mtime=0))
        assert gzip.decompress(f.read_bytes()) == payload
    print("Verified 224 marked sources, complete clearance and 672 unsteered flights.")
