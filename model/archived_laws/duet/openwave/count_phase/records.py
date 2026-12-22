"""Keep only the reported counts. No candidate operators or simulated draws."""

import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

BASE = Path(__file__).resolve().parents[1]
GUIDED = BASE / "free_age" / "delay.json.gz"
RELEASE = BASE / "free_age" / "release.json.gz"
PAIRED = BASE / "radar" / "records.json.gz"
FREE = (BASE / "holder_rate.json.gz", BASE / "holder_direction.json.gz")
PINS = {
    RELEASE: "51a5341fe71fb5692364d3fcdd23fd356099f3ae38a589101501cf1bb7c910cc",
    FREE[0]: "b965de2eaa3cbce13917fe17e2e90d3e7fd31efa3a92608feada33476d4da26d",
    FREE[1]: "c537be5648de408a1e83b56f3f8b9ac091d2d3d46fe91c362739478dd764c66f",
    GUIDED: "308dbb18427354961147eaafecd9b730160fa3eb8b8d8d8b6c60295db0352063",
    PAIRED: "d6d3fb730e7c8d556a09268a633e49fd5b560f7a0927aa807229afd62873a9e5",
}


def archived(path):
    raw = gzip.decompress(path.read_bytes())
    if sha256(raw).hexdigest() != PINS[path]:
        raise ValueError("Unexpected Duet payload")
    return json.loads(raw)


def count(trial):
    sign, rows, _ = trial
    # In the native book, edge 4 joins 0 to 4, edge 1 joins 0 to 1,
    # and face 10 lists (3,4,7,8,17). Bit one belongs to home 4.
    legs = n = k = 0
    closing = None
    resumed = False
    for row in rows:
        kind, index, setting, mask, outcome = row[:5]
        if kind == 1:
            if (
                legs != 3
                or resumed
                or index != 10
                or setting != 0
                or not 0 <= mask < 32
                or outcome != (7 if mask == 31 else 0)
            ):
                raise ValueError("Unexpected delay")
            n += 1
            k += (mask >> 1) & 1
        elif (
            kind == 0
            and 0 <= mask < 4
            and legs <= 6
            and index == (4 if legs < 6 else 1)
        ):
            if legs == 3:
                resumed = True
            if legs == 6:
                if closing is None:
                    closing = setting
                if setting not in (0, 1) or setting != closing:
                    raise ValueError("Changed final setting")
            elif setting != ((sign < 0) ^ (legs % 2)):
                raise ValueError("Wrong orientation on crossing")
            if outcome != (0 if mask != 3 else 3 if legs < 6 else 4):
                raise ValueError("Invalid movement record")
            if mask == 3:
                legs += 1
        else:
            raise ValueError("Unexpected contact")
    if (
        legs != 7
        or not 20 <= n <= 100
        or sign not in (-1, 1)
        or len(rows[-1]) != 11
        or rows[-1][-1] not in range(4)
    ):
        raise ValueError("Missing or invalid endpoint")
    return sign, n, k, int(rows[-1][-1] in (0, 3))


def panel():
    x = np.array([count(t) for t in archived(GUIDED)])
    if x.shape != (2048, 4) or np.any(x[:, 0] != 1 - 2 * (np.arange(len(x)) % 2)):
        raise ValueError("Changed trial pairing")
    return x


def reference():
    # Order is [empty, holding] x [number of approvals, number of offers].
    # Each home answers separately on a shared question. Reserve offers
    # decide the stopping rule and are excluded from both counters.
    totals = []
    for arm in archived(PAIRED):
        trips = arm["records"]
        if len(trips) != 128:
            raise ValueError("Changed stop")
        counts = np.zeros((2, 2), dtype=np.int64)
        for path, sender, relay in trips:
            if len(path) != len(relay) or arm["home"] in path:
                raise ValueError("Invalid interval")
            for i, (loads, faces, yes) in enumerate(
                (sender, np.sum(relay, axis=0)[:3])
            ):
                if not 0 <= yes <= loads + faces:
                    raise ValueError("Invalid count")
                counts[i] += [yes, loads + faces]
        totals.append(counts)
    return scale(totals)


def scale(totals):
    yes, n = np.sum(totals, axis=0).T
    rate = yes / n
    # Simultaneous 99% Clopper-Pearson. Neither denominator is fixed
    # before release, but both are fixed given the reserve trajectory.
    lo = beta.ppf(0.0025, yes, n - yes + 1)
    hi = beta.isf(0.0025, yes + 1, n - yes)
    return dict(
        counts=np.array(totals).tolist(),
        rates=rate.tolist(),
        scale=float(2 * np.log(rate[0] / rate[1])),
        interval=[float(2 * np.log(lo[0] / hi[1])), float(2 * np.log(hi[0] / lo[1]))],
    )


def local(rows, start, faces=None):
    """Rebuild the two counters in local order without prices or a remote clock."""
    tapes = [[] for _ in range(20)]
    for kind, _, side, homes, versions, _, mask, _, outcome in rows:
        key = tuple(zip(homes, versions, strict=True)) if kind == "face" else None
        for pos, (h, v) in enumerate(zip(homes, versions, strict=True)):
            delta = 0
            if outcome == "transferred":
                if kind != "reserve" or mask != 3 or side not in (0, 1):
                    raise ValueError("Invalid payment")
                delta = -1 if pos == side else 1
            tapes[h].append((v, kind, delta, (mask >> pos) & 1, key))
    totals = np.zeros((2, 2), dtype=np.int64)
    remaining = 0
    for h, tape in enumerate(tapes):
        holding = int(h == start)
        for expected, (version, kind, delta, ready, key) in enumerate(sorted(tape), 1):
            if version != expected:
                raise ValueError("Missing or repeated local record")
            if kind in ("face", "load"):
                totals[holding, 0] += ready
                totals[holding, 1] += 1
            if key is not None and faces is not None:
                faces.setdefault(key, []).append((h, holding, ready))
            holding += delta
            if holding not in (0, 1):
                raise ValueError("Invalid local holding history")
        remaining += holding
    if remaining != 1:
        raise ValueError("Lost transfer")
    return totals
