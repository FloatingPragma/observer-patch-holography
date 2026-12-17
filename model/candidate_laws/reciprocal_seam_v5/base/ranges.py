"""Seven recorded home journals on Level 202: ranges, joined origins and finite causal charts."""

from contextlib import ExitStack
from fractions import Fraction as F
from hashlib import file_digest, sha256
from math import isqrt
from zipfile import ZipFile

import numpy as np

# Native offsets of the seven receivers: a centre with three neighbours and a second with two.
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
# Two further homes whose arrivals bound every flat chart of the seven receivers.
TARGETS = (1548243015, 1451666023)
# A supplied chart in thousandths of a range for the receivers and the two homes.
CONTROL = (
    (0, 0, 0),
    (10, 840, 520),
    (998, 0, 0),
    (10, 840, -520),
    (3727005, 0, 0),
    (3726007, 0, 0),
    (3728003, 0, 0),
    (-2937094, 73127, 0),
    (-2744427, 627895, 837194),
)
MAX_H = F(5, 10**11)


def require(condition, what):
    if not np.all(condition):
        raise ValueError(what)


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def exchanges(doc):
    """The 49 recorded arrivals among the receivers and their symmetric range table."""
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


def packed_blocks(path, size):
    """Yield origin offsets, arrival versions and sharp readings using bounded memory."""
    layout = (("offset_delta", "<u8"), ("version_delta", "<i4"), ("port_and_load", "u1"))
    with ZipFile(path) as archive, ExitStack() as stack:
        streams = []
        for name, dtype in layout:
            handle = stack.enter_context(archive.open(name + ".npy"))
            version = np.lib.format.read_magic(handle)
            if version == (1, 0):
                shape, order, actual = np.lib.format.read_array_header_1_0(handle)
            elif version == (2, 0):
                shape, order, actual = np.lib.format.read_array_header_2_0(handle)
            else:
                raise ValueError("Unsupported NPY header")
            if shape != (size,) or order or actual != np.dtype(dtype):
                raise ValueError("Journal column layout differs for " + name)
            streams.append((handle, actual))
        previous_key = previous_version = 0
        for start in range(0, size, 262144):
            count = min(size - start, 262144)
            cols = [np.frombuffer(fp.read(count * t.itemsize), dtype=t) for fp, t in streams]
            if any(len(c) != count for c in cols):
                raise ValueError("Truncated journal column")
            offsets, steps, kinds = cols
            keys = np.cumsum(offsets, dtype="<u8") + np.uint64(previous_key)
            versions = np.cumsum(steps, dtype=np.int64) + previous_version
            if np.any(keys[1:] <= keys[:-1]) or (start and keys[0] <= previous_key):
                raise ValueError("Origin offsets repeat or wrap")
            previous_key, previous_version = int(keys[-1]), int(versions[-1])
            yield keys, versions, kinds
        if any(fp.read(1) for fp, _ in streams):
            raise ValueError("Trailing journal data")


def history(folder, record, pair):
    """Stream one verified journal in blocks of origin, arrival version and report."""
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
            (c < 16) & (c % 4 < 3) & ((c >= 12) == (t == 0)) & ((t == 0) == (k == owner)),
            "reading",
        )
        for origin in tuple(waiting):
            if int(k[0]) <= origin <= int(k[-1]):
                j = k.searchsorted(np.uint64(origin))
                require(
                    k[j] == origin and pair[owner, origin] == (t[j], c[j] // 4, c[j] % 4),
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
    require(rows.hexdigest() == record["raw_origin_rows_sha256"], "decoded journal hash")


def matched(streams):
    """Join the journals on their origins. Cut at each shortest block end and keep seven live prefixes."""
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
            for k, _, _ in parts:
                if np.array_equal(k, keys):
                    indexes.append(slice(None))
                    continue
                idx = k.searchsorted(keys)
                np.minimum(idx, len(k) - 1, out=idx)
                keep &= k[idx] == keys
                indexes.append(idx)
            if keep.any():
                full = keep.all()

                def project(j, col, parts=parts, indexes=indexes, full=full, keep=keep):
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
    # another stream's prefix ran out of origins first.
    for s in streams:
        for _ in s:
            pass


def delay(p, q):
    """First count at which a reading can cross between two chart points."""
    sq = sum((x - y) ** 2 for x, y in zip(p, q, strict=True))
    return 0 if not sq else isqrt(sq - 1) // 1000 + 1


def cost(points, ref, receipts):
    """Causal relations that a chart adds to the recorded ones."""
    require(len(set(points)) == len(points) == 9, "distinct stations and homes")
    panel = points[:7]
    require(
        [[delay(x, y) for x in panel] for y in panel] == ref["direct_records"],
        "wrong receiver order",
    )
    extra = []
    for row, p in zip(receipts, points[7:], strict=True):
        for i, (q, t) in enumerate(zip(panel, row["arrivals"], strict=True)):
            first = delay(p, q)
            require(1 <= first <= t, "lost dependency")
            for k in range(first, t):
                extra.append(
                    dict(
                        origin=row["origin"],
                        receiver=ref["offsets"][i],
                        chart_precedes_count=k,
                        actual_first=t,
                    )
                )
    return extra


def bounds(panel, rows):
    """Rational inequalities that exclude every flat chart with exactly the recorded relations."""
    require(tuple(panel["offsets"]) == IDS, "receiver order")
    require(tuple(r["origin"] for r in rows) == TARGETS, "wrong homes")
    x, y = [r["arrivals"] for r in rows]
    n = y[0]
    horizon = panel["productive_ticks"]
    d = panel["direct_records"]
    gap = d[0][4]
    require(gap == 3728 and d[4][0] == gap and horizon[0] == 13952, "long range")
    require(
        all(d[i][0] == d[0][i] == 1 and d[i][4] == d[4][i] == gap - 1 for i in (1, 3)),
        "neighbours",
    )
    require(
        x[0] == n + 1 and x[3] == n and y[3] == n + 1 and y[1] == n - 1,
        "shared record",
    )
    require(
        all(
            0 < t <= stop for row in rows for t, stop in zip(row["arrivals"], horizon, strict=True)
        ),
        "prefix",
    )
    early, late = gap - 1, horizon[0] - gap
    overlap = 2 * early - (late - gap)
    require(0 < early < late <= horizon[4] and overlap == 958, "long brackets")
    require(
        n - 1 + gap - 1 <= horizon[4] and 2000 <= n - 1 < n + 1 <= late - gap,
        "local brackets",
    )
    maximum = 1 + F(2, 2000)
    angles = []
    for a, b in ((x[0], x[4]), (y[0], y[4])):
        k = a - (b - 1 - gap)
        require(2000 <= b - 1 - gap < a <= late - gap, "clock comparison")
        angles.append(2 * maximum * k * (F(1, gap) + F(2, a - 1)))
    first, second = angles
    require(first < F(76, 1000) ** 2, "R angle")
    require(
        second / 2 < F(1055, 10000) and second * (1 - second / 4) < F(448, 1000) ** 2,
        "S angle",
    )
    require(maximum**2 / (n - 1 - 2 * maximum) < F(1, 1000), "parallax")
    upper = max(
        F(106, 1000) * (2 * maximum - p - q) + F(76, 1000) * q + F(448, 1000) * (p + q) + F(1, 1000)
        for p in (0, maximum)
        for q in (0, maximum)
    )
    require(upper < F(974, 1000) < 1, "strict obstruction")
    return dict(
        B_brackets=[early, late],
        common_N3=n,
        angle_square_upper=list(map(str, angles)),
        required_at_least=1,
        strict_upper=str(upper),
    )


def control(panel, rows):
    """The supplied chart adds a single relation, also after the largest allowed expansion."""
    extra = cost(CONTROL, panel, rows)
    require(len(extra) == 1, "extra relation")
    stop = max(panel["productive_ticks"])
    factors = 1 - stop * MAX_H
    for i, a in enumerate(CONTROL[:7]):
        for j, b in enumerate(CONTROL[i + 1 :], i + 1):
            t = panel["direct_records"][i][j] if j < 7 else rows[j - 7]["arrivals"][i]
            if (i, j) == (3, 8):
                t -= 1
            dsq = sum((x - y) ** 2 for x, y in zip(a, b, strict=True))
            require(
                (1000 * (t - 1)) ** 2 < dsq <= (1000 * t * factors) ** 2,
                "control margin",
            )
    return dict(
        supplied_coordinates_milli=CONTROL,
        expansion_per_count_max=str(MAX_H),
        extra=extra,
    )
