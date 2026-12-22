"""Two measured ballots at fixed initial transfers, closing readings and first moves."""

from collections import Counter
from itertools import combinations
import json

import numpy as np

from . import audit, forecast, packet, read, settle, stock


def indicator(original, alternative):
    for i, j in combinations(range(80), 2):
        if j in forecast.NEIGHBORS[i] and (original[i] < original[j]) != (
            alternative[i] < alternative[j]
        ):
            return i, j
    raise ValueError("unreadable ballot change")


def report():
    free = packet.read("free")
    ref = [free[f"{seed}_1_pp"]["ballot"] for seed in (1591014, 1591006)]
    i, j = indicator(*ref)
    source = {}
    manifests = {}
    support = set()
    clock, dest, detailed = [], [], []
    totals, changed, changed_gain, changed_dest = Counter(), 0, 0, 0
    for index, section in enumerate(("all", "ballot")):
        a = packet.read(section)
        b = packet.read(section, True)
        path = packet.VIEW / section / "manifest.json"
        manifests[section] = settle.digest(path)
        meta = json.loads(path.read_bytes())["cases"]
        for key, (_, q, arm, mask) in settle.book("ballot").items():
            row, reply = a[key], b[key]
            np.testing.assert_array_equal(row["ballot"], ref[index])
            side = (
                1
                if (row["ballot"][i] < row["ballot"][j]) == (ref[0][i] < ref[0][j])
                else -1
            )
            setting = stock.record_keys(row, reply)
            if setting != (arm, mask):
                raise ValueError("wrong control")
            support.add((*setting, side))
            sign = side * (1 if arm in ("pm", "mp") else -1)
            plan = forecast.directions(row)
            move, bits = read.departure(row, reply, plan)
            np.testing.assert_array_equal(move, audit.before(row, q, arm)[bits])
            if bits != mask:
                raise ValueError("wrong signs")
            seals = meta[key]["seals"]
            labels = [x["seal"] for x in seals]
            t = labels[0]
            if (
                len(set(labels)) != 1
                or [x["receiver"] for x in seals] != [0, 79, 47, 11]
                or t != meta[key]["writes"] + 12
            ):
                raise ValueError("inconsistent labels")
            totals[section] += meta[key]["writes"]
            clock.append((sign, t))
            dest.append((sign, move))
            detailed.append((sign, (side, t)))
            # Insist on equality pointwise in every measured setting.
            values = [
                row["initial"],
                read.flow(row),
                row["close"],
                reply["lo"],
                reply["hi"],
            ]
            if not index:
                source[setting] = values, plan, move, t, read.flow(reply)
            else:
                previous, forecast0, first, tick, second = source[setting]
                for u, v in zip(values, previous, strict=True):
                    np.testing.assert_array_equal(u, v)
                if forecast0 != plan or first != move:
                    raise ValueError("different release")
                changed += int(tick != t)
                changed_dest += int(first != move)
                changed_gain += int(not np.array_equal(second, read.flow(reply)))
    if len(support) != 512:
        raise ValueError("incomplete stock")
    return dict(
        plan=settle.digest(settle.HERE / "BALLOT_PLAN.md"),
        manifests=manifests,
        ballot=[i, j],
        first_lower=bool(ref[0][i] < ref[0][j]),
        active_writes=totals,
        changed_seal=changed,
        changed_gain_on_two=changed_gain,
        changed_first=changed_dest,
        clock=stock.census(clock, 512),
        dMean=sum(s * t for s, t in clock) / 512,
        destinations=stock.census(dest, 512),
        with_ballot=stock.census(detailed, 512),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
