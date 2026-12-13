"""Compare seven certified first-receipt journals using bounded memory."""

import argparse
from hashlib import file_digest, sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ....reciprocal_seam.runs.read_selected import packed_blocks

IDS = (
    1597151118,
    1597151106,
    1597151119,
    1597151113,
    1565594273,
    1565594284,
    1565594275,
)
COLUMNS = ["receiver", "origin", "local_record", "ingress", "initial_load"]


def require(condition, what):
    if not np.all(condition):
        raise ValueError(what)


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def exchanges(doc):
    require(doc["columns"] == COLUMNS and len(doc["rows"]) == 49, "exchange layout")
    pair = {(a, b): (t, p, v) for a, b, t, p, v in doc["rows"]}
    require(set(pair) == {(a, b) for a in IDS for b in IDS}, "exchange identities")
    d = np.array([[pair[a, b][0] for b in IDS] for a in IDS])
    require(
        np.array_equal(d, d.T) and np.array_equal(d == 0, np.eye(7)) and d.min() == 0,
        "reciprocal range",
    )
    require(d[:, :, None] <= d[:, None, :] + d[None, :, :], "exchange triangle")
    for a, b in pair:
        t, p, v = pair[a, b]
        require(v == pair[b, b][2] and (p == 3) == (t == 0), "home load or slot")
    # The known direct suppliers are named in native slot order.
    for root, leaves in [(0, [1, 2, 3]), (4, [5, 6])]:
        for slot, j in enumerate(leaves):
            require(pair[IDS[root], IDS[j]][:2] == (1, slot), "supplier registration")
    return pair, d


def history(folder, record, pair):
    owner = record["receiver"]
    f = folder / f"{owner}.npz"
    require(digest(f) == record["journal_sha256"], "journal hash")
    waiting = set(IDS)
    horizon = record["productive_ticks"]
    require(0 < horizon < 2**26, "horizon")
    seen = np.zeros(horizon + 1, dtype=np.int64)
    rows = sha256()
    for k, t, c in packed_blocks(f, record["origins"]):
        require(t.min() >= 0 and t.max() <= horizon, "uncovered arrival")
        require(
            (c < 16)
            & (c % 4 < 3)
            & ((c >= 12) == (t == 0))
            & ((t == 0) == (k == owner)),
            "reading",
        )
        for origin in tuple(waiting):
            if int(k[0]) <= origin <= int(k[-1]):
                j = k.searchsorted(np.uint64(origin))
                require(
                    k[j] == origin
                    and pair[owner, origin] == (t[j], c[j] // 4, c[j] % 4),
                    "exchange replay",
                )
                waiting.remove(origin)
        raw = np.empty(
            len(k),
            dtype=[("key", "<u8"), ("version", "<u4"), ("load", "u1"), ("port", "u1")],
        )
        raw["key"], raw["version"], raw["load"], raw["port"] = k, t, c % 4, c // 4
        rows.update(raw)
        del raw
        seen += np.bincount(t, minlength=len(seen))
        yield k, t.astype(np.int32), c
    require(not waiting and np.all(seen > 0), "incomplete journal")
    require(
        rows.hexdigest() == record["raw_origin_rows_sha256"], "decoded journal hash"
    )


def matched(streams):
    """Cut at each shortest block end. Intersect only the seven live prefixes."""
    buf = [next(s, None) for s in streams]
    while all(b is not None for b in buf):
        end = min(b[0][-1] for b in buf)
        parts = []
        for j, b in enumerate(buf):
            i = len(b[0]) if b[0][-1] == end else b[0].searchsorted(end, side="right")
            parts.append(tuple(col[:i] for col in b))
            buf[j] = tuple(col[i:] for col in b)
        keys = min((b[0] for b in parts), key=len)
        if len(keys):
            keep = np.ones(len(keys), bool)
            indexes = []
            for k, t, c in parts:
                if np.array_equal(k, keys):
                    indexes.append(slice(None))
                    continue
                idx = k.searchsorted(keys)
                np.minimum(idx, len(k) - 1, out=idx)
                keep &= k[idx] == keys
                indexes.append(idx)
            if keep.any():
                full = keep.all()

                def project(j, col):
                    a = parts[j][col]
                    idx = indexes[j]
                    if full:
                        return a[idx]
                    return a[keep if isinstance(idx, slice) else idx[keep]]

                yield (
                    keys if full else keys[keep],
                    [project(j, 1) for j in range(7)],
                    [project(j, 2) for j in range(7)],
                )
        for j, b in enumerate(buf):
            if not len(b[0]):
                buf[j] = next(streams[j], None)
    # Force every decoder to check the last block and trailing data, even if
    # another stream's prefix ran out of native keys first.
    for s in streams:
        for _ in s:
            pass


def index_rows(labels, kind, categories):
    return np.bincount(labels * categories + kind, minlength=3 * categories).reshape(
        3, -1
    )


class Limits:
    """Extrema by central receipt tick. Break equal arrivals by smallest origin."""

    def __init__(self, horizon):
        self.value = np.full(horizon + 1, 2**30, dtype=np.int64)
        self.origin = np.zeros(horizon + 1, dtype=np.uint64)

    def add(self, keys, a, b):
        # Lexicographic minimum of (signed B arrival, local row number).
        # Native keys are increasing both within and between chunks.
        scale = len(keys)
        order = np.full(len(self.value), 2**62, dtype=np.int64)
        np.minimum.at(order, a, b.astype(np.int64) * scale + np.arange(scale))
        better = order // scale < self.value
        self.value[better], idx = np.divmod(order[better], scale)
        self.origin[better] = keys[idx]


class Budget:
    """First common cutoff where estimates from the selected receipts coincide."""

    def __init__(self, horizon):
        self.lower = np.full(horizon + 1, -1, dtype=np.int32)
        self.upper = np.full(horizon + 1, 2**30, dtype=np.int32)

    def add(self, budget, lower, upper):
        np.maximum.at(self.lower, budget, lower)
        np.minimum.at(self.upper, budget, upper)

    def resolution(self, direct):
        lo = np.maximum.accumulate(self.lower)
        hi = np.minimum.accumulate(self.upper)
        resolved = np.flatnonzero(lo == hi)
        if not len(resolved):
            return None
        t = int(resolved[0])
        require(lo[t] == direct and hi[t] == direct, "cutoff estimate")
        prev = [int(lo[t - 1]), int(hi[t - 1])] if t and lo[t - 1] >= 0 else None
        return dict(cutoff=t, before=prev, range=int(lo[t]))


def dependence(d, horizons):
    """Count strict ancestor pairs, including local chains and home commits."""

    def ancestor(i, j):
        if i == j:
            return horizons[i] * (horizons[i] + 1) // 2
        k = horizons[j] - int(d[i, j])
        m = min(horizons[i], k)
        return 0 if m < 0 else (m + 1) * (k + 1) - m * (m + 1) // 2

    counts = [[ancestor(i, j) for j in range(7)] for i in range(7)]
    events = sum(h + 1 for h in horizons)
    comparable = sum(map(sum, counts))
    return dict(
        events=events,
        ancestor_pairs=counts,
        ordered=comparable,
        incomparable=events * (events - 1) // 2 - comparable,
        three_separate_arms=all(
            int(d[i, j]) == 2 for i, j in combinations([1, 2, 3], 2)
        ),
    )


def summarize(streams, d, horizons):
    horizon, other_horizon = horizons[0], horizons[4]
    budgets = [Budget(max(horizons)) for _ in range(3)]
    # Only the local ticks of observer 0 define the three reporting intervals.
    counts = np.zeros((3, 4), np.int64)
    slots = np.zeros((3, 3, 3), np.int64)
    ranges = np.full((3, 2), [horizon + 1, -1])
    lag = np.zeros((3, horizon + other_horizon + 1), np.int64)
    first, last = Limits(horizon), Limits(horizon)
    witnesses = [{} for _ in range(3)]
    lower = np.full(3, -1)
    upper = np.full(3, 2**30)
    extra = None
    total = 0
    for keys, t, c in matched(streams):
        for code in c[1:]:
            require(code % 4 == c[0] % 4, "same origin, different load")
        for i, j in combinations(range(7), 2):
            if (i, j) == (0, 4):
                # Compare this direct range only after deriving its bounds.
                continue
            require(
                (np.abs(t[i] - t[j]) <= d[i, j]) & (t[i] + t[j] >= d[i, j]),
                "arrival triangle",
            )
        total += len(keys)
        # Exclude every home-exchange origin from all predictions.
        if any(int(keys[0]) <= n <= int(keys[-1]) for n in IDS):
            keep = ~np.isin(keys, np.asarray(IDS, dtype=np.uint64))
            keys, t, c = keys[keep], [a[keep] for a in t], [a[keep] for a in c]
        if not len(keys):
            continue
        a, b = t[0], t[4]
        # A post-selected discriminator for the stationary order comparison.
        target = 1510014976
        if int(keys[0]) <= target <= int(keys[-1]):
            j = keys.searchsorted(np.uint64(target))
            if keys[j] == target:
                extra = dict(
                    origin=target,
                    load=int(c[0][j] % 4),
                    arrivals=[int(v[j]) for v in t],
                    ingress=[int(v[j] // 4) for v in c],
                )
        win = np.minimum(np.minimum(t[1], t[2]), t[3])
        p = np.where(t[1] == win, 0, np.where(t[2] == win, 1, 2))
        ties = sum((u == win).astype(np.int8) for u in t[1:4])
        require((a == 1 + win) & (c[0] // 4 == p), "central prediction")
        # At the other receiver the third supplier is not in the panel.
        # Its later slot can win only by arriving strictly earlier.
        u = np.minimum(t[5], t[6])
        q = np.where(b <= u, 2, np.where(t[5] <= t[6], 0, 1))
        require((b <= u + 1) & (c[4] // 4 == q), "second receiver prediction")
        label = 3 * (a - 1) // horizon
        counts += index_rows(label, ties, 4)
        slots += index_rows(label, 3 * p + q, 9).reshape(3, 3, 3)
        lag += index_rows(label, b - a + horizon, lag.shape[1])
        delta, combined = np.abs(a - b), a + b
        for budget, cut in zip(
            budgets, [a, np.maximum(a, b), np.maximum.reduce(t)], strict=True
        ):
            budget.add(cut, delta, combined)
        first.add(keys, a, b)
        last.add(keys, a, -b)
        for k in range(3):
            ids = np.flatnonzero(label == k)
            if not len(ids):
                continue
            left, right = a[ids], b[ids]
            ranges[k, 0] = min(ranges[k, 0], int(left.min()))
            ranges[k, 1] = max(ranges[k, 1], int(left.max()))

            def witness(j):
                return dict(
                    origin=int(keys[j]),
                    load=int(c[0][j] % 4),
                    arrivals=[int(v[j]) for v in t],
                    ingress=[int(v[j] // 4) for v in c],
                )

            delta = np.abs(left - right)
            s = left + right
            if delta.max() > lower[k]:
                lower[k] = int(delta.max())
                witnesses[k]["lower"] = witness(ids[delta.argmax()])
            if s.min() < upper[k]:
                upper[k] = int(s.min())
                witnesses[k]["upper"] = witness(ids[s.argmin()])
            if "tie" not in witnesses[k]:
                tied = ids[ties[ids] > 1]
                if len(tied):
                    witnesses[k]["tie"] = witness(tied[0])
    require(total == int(counts.sum()) + 7, "named home reports")
    require(lower.max() <= d[0, 4] <= upper.min(), "held range")
    spread = -last.value - first.value
    phases = []
    for k in range(3):
        where = np.flatnonzero(lag[k])
        n = int(counts[k].sum())
        if not n:
            phases.append(dict(origins=0))
            continue
        start, stop = ranges[k]
        tick = int(start + spread[start : stop + 1].argmax())
        direct = int(d[0, 4])
        forward, backward = int(lag[k, horizon + direct]), int(lag[k, horizon - direct])
        phases.append(
            dict(
                same_origin_dependencies=dict(
                    observer_0_before_B=forward,
                    B_before_observer_0=backward,
                    incomparable=n - forward - backward,
                ),
                worst_same_tick=dict(
                    observer_0=tick,
                    other=[int(first.value[tick]), -int(last.value[tick])],
                    origins=[int(first.origin[tick]), int(last.origin[tick])],
                    minimax_ticks=float(spread[tick]) / 2,
                ),
                origins=n,
                observer_0_ticks=ranges[k].tolist(),
                earliest_supplier_multiplicity=counts[k, 1:].tolist(),
                reversed_priority_disagreements=int(counts[k, 2:].sum()),
                ingress_joint=slots[k].tolist(),
                other_minus_0=[int(where[0] - horizon), int(where[-1] - horizon)],
                distinct_differences=len(where),
                direct_range_bounds=[int(lower[k]), int(upper[k])],
                witnesses=witnesses[k],
            )
        )
    require(total > 7, "no independent origins")
    return dict(
        shared_origins=total,
        extra_home=extra,
        external_origins=total - 7,
        joint_range_bounds=[int(lower.max()), int(upper.min())],
        direct_exchange=int(d[0, 4]),
        earliest_resolution={
            name: budget.resolution(d[0, 4])
            for name, budget in zip(
                ["observer_0", "observer_0_and_B", "all_seven"], budgets, strict=True
            )
        },
        thirds=phases,
    )


def certify(path, home):
    """Bind two independent producers of the central records before comparison."""
    base = json.loads(Path(__file__).with_name("census_7904.json").read_bytes())
    r = json.loads(path.read_bytes())
    require(
        r["release"] == base["release"]
        and r["base_seed"] == base["seed"]
        and r["level"] == 202
        and r["key_offset_base"] == base["key_offset_base"]
        and r["observer_native_address"] == base["central_observer"]
        and r["supplier_offsets_by_native_slot"] == list(IDS[1:4]),
        "receiver identity",
    )
    require(
        r["first_halo_version"] == r["last_exact_version"] + 1
        and not r["closure_certified"]
        and r["material_boundary"]["core_certified"]
        and r["nested_control"]["previous_prefix_sha256"]
        == base["inputs_sha256"]["level202-central-journal.npz"]
        and r["nested_control"]["unchanged_through_version"] == 7904,
        "certified prefix",
    )
    require(
        r["origin_count"] == home["origins"]
        and r["last_exact_version"] == home["productive_ticks"]
        and r["journal_file_sha256"] == home["journal_sha256"]
        and r["raw_origin_rows_sha256"] == home["raw_origin_rows_sha256"],
        "central streams differ",
    )
    return dict(
        receipt_sha256=digest(path),
        journal_file_sha256=r["journal_file_sha256"],
        raw_origin_rows_sha256=r["raw_origin_rows_sha256"],
        release=r["release"],
        seed=r["base_seed"],
    )


def read(folder, central=None):
    report = folder / "histories.json"
    header = json.loads(report.read_bytes())
    path = folder / "exchanges.json"
    require(digest(path) == header["exchanges_sha256"], "exchange hash")
    pair, d = exchanges(json.loads(path.read_bytes()))
    by_id = {r["receiver"]: r for r in header["records"]}
    require(len(header["records"]) == 7 and set(by_id) == set(IDS), "receivers")
    sources = [history(folder, by_id[n], pair) for n in IDS]
    horizons = [by_id[n]["productive_ticks"] for n in IDS]
    return dict(
        central=certify(central, by_id[IDS[0]]) if central else None,
        histories_sha256=digest(report),
        exchanges_sha256=header["exchanges_sha256"],
        offsets=list(IDS),
        productive_ticks=horizons,
        direct_records=d.tolist(),
        record_order=dependence(d, horizons),
        **summarize(sources, d, horizons),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument(
        "--central", type=Path, required=True, help="independent level202-central.json"
    )
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    text = json.dumps(read(args.folder, args.central), indent=2) + "\n"
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end="")
