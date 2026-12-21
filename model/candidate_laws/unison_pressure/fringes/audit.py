"""Cross the recorded Ramsey signs with independent motion and force channels."""

from pathlib import Path
from collections import Counter
import math
import sys
import json
from hashlib import sha256
import numpy as np
from ...unison_tally.meters import MARK, OTHER, OPEN, FROM_ZERO, require
from ..material import WIDTH
from ..audit import trace, decode
from ..mechanics import recoil
from ...unison_loom.circuit_work.release import load, PIN
from ...unison import observer
from .probe import CYCLES, N, Apparatus, model
from .release import PANELS


def radius(n):
    tests = (n // 2) * CYCLES * 12
    return math.sqrt(2 * math.log(2 * tests / 0.01) / N) + 1e-8


def code(hand, n):
    return np.array([model(hand, i) for i in range(1, 3 * n)])


def closest(entries):
    return min(
        np.max(abs(entries[j:] - entries[j - 1]), axis=1).min()
        for j in range(1, len(entries))
    )


def estimate(signs):
    # The counts include a sentinel so no shot cannot be mistaken for zero plus.
    require(np.all((signs >= 1) & (signs <= N + 1)), "counts")
    return 2 * (signs - 1).astype(float) / N - 1


def read(signs, codebook, width):
    return (
        np.flatnonzero(np.max(abs(codebook - estimate(signs)), axis=1) <= width) + 1
    ).tolist()


def local_pair(outward, returning, book, eps, total):
    b = read(outward, book, eps)
    a = read(returning, book, eps)
    return [(u, v) for u in a for v in b if u + v <= total]


def match(info, tab):
    lab = tab["lab"]
    rows, n, _ = lab.shape
    log = lab[:, :, 4 + n :].reshape(rows, n, -1, Apparatus.width)
    basic = np.concatenate(
        [lab[:, :, : 4 + n], log[:, :, :, :WIDTH].reshape(rows, n, -1)], axis=-1
    )
    data = decode(info, dict(lab=basic, close=tab["close"]))
    tracks = trace(data, True)
    gain = lab[:, :, OTHER].max(0).astype(np.int64) - lab[:, :, OPEN].max(0)
    zero = lab[:, :, FROM_ZERO].max(0) - gain * data[0][1][0]
    reports = {}
    for r, h, k in zip(*np.where(log[:, :, :, WIDTH:].any(axis=3))):
        rec = log[r, h, k]
        t, rem = divmod(int(rec[MARK] - zero[h]), int(gain[h]))
        require(not rem and (t, h) not in reports, "mark")
        reports[t, h] = rec[WIDTH:].reshape(3, 4)
    return tracks, reports


def audit_signs(hand, info, tab):
    n = len(info["neighbors"])
    tracks, reports = match(info, tab)
    counts = Counter(born=tracks["counts"]["born"])
    sizes = []
    book = code(hand, n)
    eps = radius(n)
    details = []
    joined = []
    aliases = []
    direct = Counter()
    shots = 0
    for (t, x), track in tracks["traces"].items():
        legs = track["legs"][:CYCLES]
        if not legs:
            continue
        counts["with_period"] += 1
        path = track["path"]
        by_arm = [[], [], []]
        for j, h in enumerate(path[1:], 1):
            if (t + j, h) not in reports:
                continue
            for lane, reading in enumerate(reports[t + j, h]):
                if reading.any():
                    by_arm[lane].append(reading)
        public = []
        for j in range(len(legs)):
            first, second, complete = (lane[j] for lane in by_arm)
            states = local_pair(first, second, book, eps, 3 * n)
            # Known band and two pointer reports only, before matching to motion.
            counts["cycles"] += 1
            sizes.append(len(states))
            shots += N * 12
            require(states, "no phase solution")
            phase = estimate(complete)
            u, v = states[0]
            target = model(hand, 2 * u * v)
            if hand == "loom":
                require(
                    all((i - u) % 12 == 0 and (k - v) % 12 == 0 for i, k in states),
                    "unexpected alias",
                )
            else:
                require(len(states) == 1, "unresolved")
            good = max(abs(target - phase)) <= eps
            clear = max(abs(phase)) > eps
            counts["full"] += int(good)
            counts["excludes_erased"] += int(clear)
            counts["excludes_per_step"] += int(
                max(abs(model(hand, u + v) - phase)) > eps
            )
            counts["single"] += int(len(states) == 1)
            a, b, r, f, g, s, bank = legs[j]
            require((a, b) in states and good, "phase misses actual measurement")
            if len(states) == 1:
                require(a + b == u + v and a - b == u - v, "period and orientation")
                counts["range"] += int(r == abs(u - v))
                if r != abs(u - v):
                    aliases.append((t, x, j, r, abs(u - v)))
                if u == v:
                    direct[2 * u] += 1
                counts["rest"] += int(u == v)
                counts["moved"] += int(u != v)
                public.append((u, v))
                if j:
                    i, k = public[j - 1]
                    require(i * k == u * v, "phase area")
                    counts["different_duration"] += int(i + k != u + v)
                    counts["changed_drift"] += int(i - k != u - v)
        if public:
            if len({u + v for u, v in public}) > 1:
                counts["change_tracks"] += 1
                details.append([(t, x), public])
            result = recoil([(a[3], a[4]) for a in track["legs"]])
            if result is not None:
                k, e, p = result
                u, v = public[0]
                require((e, p) == (u + v, u - v), "mechanical comparison")
                counts["recoil"] += 1
                stationary = any(i == j for i, j, *_ in track["legs"])
                counts["cross_rest"] += int(stationary)
                joined.append(
                    dict(
                        start=[t, x],
                        mechanical_at=k + 1,
                        charge_cycles=public,
                        stationary=stationary,
                        square=e**2 - p**2,
                        exchanges=[list(leg[3:5]) for leg in track["legs"][: k + 1]],
                        local_steps=[q.tolist() for q in (by_arm[0][0], by_arm[1][0])],
                        held=[q.tolist() for q in by_arm[2]],
                    )
                )
    return dict(
        counts=counts,
        min_pairs=min(sizes, default=None),
        max_pairs=max(sizes, default=None),
        epsilon=eps,
        changes=details,
        matched=joined,
        stationary_counts=direct,
        shortcuts=aliases,
        scored_signs=shots,
    )


def audit(root, panel):
    out = {}
    for hand in ("spindle", "loom"):
        dest = root / hand
        payload = (dest / "manifest.json").read_bytes()
        manifest = json.loads(payload)
        require(
            manifest["law"] == "Unison Pressure with Ramsey probes"
            and manifest["kernel"] == PIN
            and manifest["hand"] == hand
            and (manifest["shots"], manifest["cycles"]) == (N, CYCLES),
            "manifest",
        )
        print(hand, sha256(payload).hexdigest())
        records = {}
        totals = Counter()
        for (level, seed), row in zip(PANELS[panel], manifest["releases"], strict=True):
            path = dest / f"L{level}-{seed}"
            require(
                path.name == row["name"]
                and row["files"]
                == {p.name: sha256(p.read_bytes()).hexdigest() for p in path.iterdir()},
                "archive",
            )
            sample = load(path)
            n = len(sample[0]["faces"])
            who = 0 if hand == "spindle" else n - 1
            info, tab, _, receipt = observer.delivered(
                *sample, who=who, corner_bundle=True
            )
            require(
                receipt == row["receipts"][int(who != 0)]
                and sample[0]["level"] == level
                and sample[0]["seed"] == seed,
                "receipt",
            )
            result = audit_signs(hand, info, tab)
            records[path.name] = result
            totals.update(result["counts"])
            print(
                hand,
                path.name,
                result["min_pairs"],
                result["max_pairs"],
                result["counts"],
                flush=True,
            )
            del sample, info, tab
        print(hand, totals)
        out[hand] = records
    (root / "fringes.json").write_text(
        json.dumps(out, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    print("Unison Pressure with Ramsey probes. The final law remains open.")
    audit(Path(sys.argv[1]), sys.argv[2])
