"""Exact cone constraints for two neighbouring reception records on the shared cut."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from ..slice202 import ranges_limit as archive
from ..slice202.ranges import IDS, digest, packed_blocks, require
from ..slice202.ranges_relax import SPACE, cost

TARGETS = (1548243015, 1451666023)
PANEL_SHA = "a5e86b452c1ed78188ec8dc4837a34b5af91ecea6ae314af08c95a1dd912fe18"
MANIFEST = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
RECORD = Path(__file__).with_suffix(".json")
# Supplied control coordinates in thousandths. The seven stations are unchanged.
CONTROL = SPACE[:7] + ((-2937094, 73127, 0), (-2744427, 627895, 837194))
MAX_H = F(5, 10**11)
PLAYER_SHA = "0628fa657a4848b97d34daed89d043b97e44184de72e7d40a7f063fef8c6cbb8"


def extract(folder, panel):
    header = folder / "histories.json"
    require(digest(header) == panel["histories_sha256"], "different journal set")
    records = {r["receiver"]: r for r in json.loads(header.read_bytes())["records"]}
    found = {k: [] for k in TARGETS}
    for observer in IDS:
        rec = records[observer]
        path = folder / f"{observer}.npz"
        require(digest(path) == rec["journal_sha256"], "different receiver")
        for keys, times, codes in packed_blocks(path, rec["origins"]):
            for origin in TARGETS:
                if int(keys[0]) <= origin <= int(keys[-1]):
                    j = keys.searchsorted(np.uint64(origin))
                    require(keys[j] == origin, "home absent")
                    found[origin].append((int(times[j]), int(codes[j])))
            if int(keys[-1]) >= max(TARGETS):
                break
    rows = []
    for origin, hits in found.items():
        require(len(hits) == len(IDS), "coverage")
        times, codes = zip(*hits, strict=True)
        loads = {x % 4 for x in codes}
        require(
            len(loads) == 1 and max(loads) <= 2 and max(codes) < 12, "home load or slot"
        )
        rows.append(
            dict(
                origin=origin,
                load=loads.pop(),
                arrivals=list(times),
                ingress=[x // 4 for x in codes],
            )
        )
    return rows


def bounds(panel, rows):
    """Certify outward-rounded constants in expansion.md using rational inequalities."""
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
        x[0] == n + 1 and x[3] == n and y[3] == n + 1 and y[1] == n - 1, "shared record"
    )
    require(
        all(
            0 < t <= stop
            for row in rows
            for t, stop in zip(row["arrivals"], horizon, strict=True)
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
        F(106, 1000) * (2 * maximum - p - q)
        + F(76, 1000) * q
        + F(448, 1000) * (p + q)
        + F(1, 1000)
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


def clock_margin():
    """Earlier conformal intervals may be as short as 99.5% of later ones."""
    kappa, m = F(995, 1000), F(1014, 1000)
    require(1 + (7456 / kappa - 7454) / 2827 < m, "clock upper")
    r, s = [
        2 * m * span * (F(1, 3728) + F(2, t - 1) / kappa)
        for t, span in [(2939, 3), (2938, 111)]
    ]
    u, v = F(762, 10000), F(4506, 10000)
    require(
        r < u * u and s / 2 < F(1073, 10000) < v and s * (1 - s / 4) < v * v,
        "drift angles",
    )
    require(m * m / (2937 * kappa - 2 * m) < F(1, 1000), "drift parallax")
    upper = (u + 2 * v) * m + F(1, 1000)
    require(upper < F(993, 1000) < kappa, "no exact fit with drift")
    # For exponential expansion use log(1+x) <= x on the long brackets.
    cap = F(2, 7454 * 6496)
    require(cap < F(414, 10**10), "two-clock limit")
    return dict(
        min_earlier_to_later=str(kappa),
        strict_upper=str(upper),
        two_brackets_only_rate_upper=str(cap),
    )


def control(panel, rows):
    """Check the worst shrinkage for every starting epoch, for both directions."""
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


def check_player(path, panel, rows):
    """Compare the displayed bins with the two individual central receipts."""
    require(digest(path) == PLAYER_SHA, "player export changed")
    view = json.loads(path.read_bytes())
    centre = panel["central"]
    last = panel["productive_ticks"][0]
    require(
        view["observer_offset"] == IDS[0]
        and view["manifest_sha256"] == MANIFEST
        and view["journal_sha256"] == centre["journal_file_sha256"]
        and all(view[key] == centre[key] for key in ("seed", "release"))
        and view["complete_through_version"] == last
        and view["first_halo_version"] == last + 1
        and view["closure_certified"] is False,
        "different central history",
    )
    bins = view["shell_bins"]
    width = view["origin_shell_width"]
    require(width == 32 and len(bins) == last // width + 1, "coverage")
    for i, row in enumerate(bins):
        require(
            row["first_version"] == i * width
            and row["last_version"] == min((i + 1) * width - 1, last)
            and row["count"] == sum(row["loads"]),
            "bin coverage or total",
        )
    require(
        np.sum([b["loads"] for b in bins], axis=0).tolist() == view["load_counts"]
        and sum(view["load_counts"]) == view["origins"] == 284099809,
        "load totals",
    )
    (shell,) = {r["arrivals"][0] // width for r in rows}
    require(bins[shell]["count"] == 273405, "joint shell")
    return bins[shell]


def read(folder=None, player=None):
    require(digest(archive.PANEL) == PANEL_SHA, "panel changed")
    panel = json.loads(archive.PANEL.read_bytes())
    rows = (
        extract(folder, panel)
        if folder
        else json.loads(RECORD.read_bytes())["receipts"]
    )
    require(
        [(r["load"], r["arrivals"][0], r["arrivals"][4]) for r in rows]
        == [(2, 2939, 6665), (1, 2938, 6556)],
        "drift comparison inputs",
    )
    if player:
        print("Player shell", check_player(player, panel, rows))
    result = dict(
        release=panel["central"]["release"],
        seed=panel["central"]["seed"],
        manifest_sha256=MANIFEST,
        panel_sha256=PANEL_SHA,
        receivers=IDS,
        receipts=rows,
        obstruction=bounds(panel, rows),
        drift=clock_margin(),
        control=control(panel, rows),
        inferred_lambda=None,
    )
    return json.loads(json.dumps(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path)
    parser.add_argument("--player", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.folder:
        parser.error("--write requires original journals")
    record = read(args.folder, args.player)
    if args.write:
        RECORD.write_text(json.dumps(record, indent=2) + "\n")
    require(record == json.loads(RECORD.read_bytes()), "changed comparison")
    print(record["obstruction"], record["control"]["extra"])
