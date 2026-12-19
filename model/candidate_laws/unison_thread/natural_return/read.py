"""Read committed excursions using only local appointment lists and contact words."""

import argparse
from collections import Counter
import json
from pathlib import Path
import numpy as np

from ...chime import memory, sphere
from .. import law, run, window

HERE = Path(__file__).parent
N = 22
KEYS = {"phase": "L3-1503001", "confirm": "L3-1513001"}


def follow(origin, q, codes, visits, edges):
    """Track one hand through both sides of each contact until first release."""
    place = origin
    closes = [origin]
    events = []
    same = []
    cancel = None
    for t, slots in enumerate(visits, 1):
        k = 0
        while k < 3:
            other = int(slots[place, k])
            (back,) = np.flatnonzero(slots[other] == place)
            c = int(codes[place, t - 1, k])
            a, b, x, y = (c // m % 3 for m in (27, 9, 3, 1))
            e = edges[place][other]
            reverse = int(codes[other, t - 1, back])
            if (
                a != 1 + (q if cancel is None else 0)
                or reverse != 27 * b + 9 * a + 3 * y + x
                or c >= 81
                or x + y != a + b
                or abs(y - x) > 1
                or e != edges[other][place]
            ):
                raise ValueError("mismatched contact or path")
            swap = (a + b) % 2 == 1 and x != a
            events.append([t, e, place, other, k, int(back), c, reverse])
            if a == b and a != 1:
                same.append([t, e])
            if abs(a - b) == 2:
                cancel = [t, e, place, other]
            if swap:
                place, k = other, int(back)
            k += 1
        closes.append(place)
        if cancel is not None:
            return dict(
                origin=origin,
                q=q,
                t=t,
                j=place,
                ambiguous=bool(same),
                same=same,
                cancel=cancel,
                closes=closes,
                events=events,
            )
    return None


def excursion(track):
    """Find the last launch from the release site and a full remote hold."""
    j, t = track["j"], track["t"]
    route = track["closes"]
    if j not in route[:-1]:
        return None
    start = t - 1 - route[:-1][::-1].index(j)
    if t - start < 2:
        return None
    visits = [r for r in track["events"] if r[0] > start]
    outward = next(
        r for r in visits if r[0] == start + 1 and r[6] // 27 != r[6] // 3 % 3
    )
    if outward[2] != j:
        raise ValueError("wrong sender")
    launch = [outward[:2]] if start else []
    holds = []
    for u in range(start + 2, t):
        events = [r for r in visits if r[0] == u]
        b = route[u - 1]
        if (
            b != route[u]
            or len(events) != 3
            or any(r[2] != b or r[6] // 27 != r[6] // 3 % 3 for r in events)
        ):
            continue
        if not holds or holds[-1][-1] != u - 1:
            holds.append([])
        holds[-1].append(u)
    dwell = max(holds, key=len, default=[])
    b = route[dwell[0] - 1] if dwell else None
    replies = [r for r in visits if r[0] in dwell]
    reply = [r[:2] for r in replies if r[3] != j]
    eligible = bool(reply and not track["ambiguous"] and track["cancel"][2] == j)
    return dict(
        **track,
        start=start,
        b=b,
        arrival=dwell[0] - 1 if dwell else None,
        dwell=dwell,
        launch=launch,
        reply=reply,
        all_reply=[r[:2] for r in replies],
        eligible=eligible,
    )


def routes(info, lab):
    """No hand sign, field report or opening meter is an argument."""
    if lab.shape != (N, len(info["faces"]), 3):
        raise ValueError("wrong window")
    slots = memory.chart(info)[2]
    edges = [
        dict(zip(adj, map(int, row), strict=True))
        for adj, row in zip(info["neighbors"], slots, strict=True)
    ]
    codes = sphere._codes(info).reshape(len(edges), -1, 3)[:, :N]
    releases = []
    count = Counter()
    for i, initial in enumerate(info["initial_loads"]):
        if initial == 1:
            continue
        count["at_opening"] += 1
        track = follow(i, initial - 1, codes, lab, edges)
        if track is None:
            count["censored"] += 1
            continue
        count["releases"] += 1
        count["ambiguous_releases"] += int(track["ambiguous"])
        releases.append(track)
    if len({(r["t"], r["j"]) for r in releases}) != len(releases):
        raise ValueError("two hands per release")
    if len(releases) != 2 * np.sum((codes // 27 == 0) & (codes // 9 % 3 == 2)):
        raise ValueError("missed cancellation")
    rows = sorted(
        [row for r in releases if (row := excursion(r)) is not None],
        key=lambda r: (r["t"], r["j"]),
    )
    count["excursions"] = len(rows)
    count["ambiguous_excursions"] = sum(r["ambiguous"] for r in rows)
    count["full_holds"] = sum(bool(r["dwell"]) for r in rows)
    count["ambiguous_holds"] = sum(bool(r["dwell"]) and r["ambiguous"] for r in rows)
    count["eligible"] = sum(r["eligible"] for r in rows)
    count["eligible_launch"] = sum(bool(r["launch"]) and r["eligible"] for r in rows)
    return dict(count), rows


def compact(panel):
    if panel == "phase":
        info, tape, *_ = run.receive(KEYS[panel], 0, run.HERE / panel)
    elif panel == "confirm":
        info, tape, _ = window.read()
    else:
        raise ValueError(panel)
    return routes(info, tape["lab"][:N])


def export(root):
    """Authenticate full runs, discard all detector answers and compare selections."""
    panel = root.name
    key = KEYS[panel]
    row = run.manifest(root)[key]
    digest = run.booking.digest
    header = (
        run.HERE / ("confirm_view" if panel == "confirm" else panel) / "manifest.json"
    )
    if digest(header) != digest(root / "manifest.json"):
        raise ValueError("different start")
    base = root / key
    if row["files"] != {f: digest(base / f) for f in run.booking.FILES}:
        raise ValueError("unverified archive")
    log = json.loads((base / "home.json").read_bytes())
    with np.load(base / "pass.npz") as inputs, np.load(base / "versions.npz") as saved:
        tape, book = dict(inputs), dict(saved)
    law.audit(log, tape, book)
    if (
        log["passes"] != row["writes"]
        or log["strict_repairs"] != row["strict"]
        or key != f"L{log['level']}-{log['seed']}"
    ):
        raise ValueError("wrong run")
    items = compact(panel)
    counts, rows = items
    stations = {0, 1279}
    for r in rows:
        if r["eligible"]:
            stations.update([r["j"], r["b"]])
    receipts = []
    for station in sorted(stations):
        # The public commitment check includes the signs. None is passed to routes.
        info, meters, answers, seal = law.deliver(log, tape, book, station)
        del answers
        if (
            "seed" in info
            or seal["receiver"] != station
            or seal["active_sha256"] != row["seals"][0]["active_sha256"]
            or (station in (0, 1279) and seal not in row["seals"])
        ):
            raise ValueError("inconsistent receipt")
        if routes(info, meters["lab"][:N]) != items:
            raise ValueError("different tracks")
        receipts.append(seal)
        del info, meters
    return dict(
        key=key,
        manifest=digest(header),
        plan=digest(HERE / "PLAN.md"),
        window=N,
        receivers=receipts,
        counts=counts,
        rows=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "confirm", type=Path, help="Directory of the complete L3-1513001 settlement"
    )
    args = parser.parse_args()
    if args.confirm.name != "confirm":
        parser.error("expected a directory named confirm")
    report = dict(phase=export(run.HERE / "phase"), confirm=export(args.confirm))
    print(json.dumps(report, indent=1, allow_nan=False))
