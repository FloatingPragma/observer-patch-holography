"""Index hypothetical centres separately on every 3+ repair group."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
import struct

import numpy as np

from . import gravity_index as g
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")
DATA = OUT.with_name("collective_dates.bin")
SOURCE = "e048af98dd2c6a7c78dd24956ee67547c4366ae9d2cef8554b99d2bfc7afcabc"
PIN = "a52a388e12a91b83ca17f46da4700716be957c73cc49d46794ca88ed9e11032b"
GROUPS, HOMES = 139530, 885430
GROUP = np.dtype(
    [
        ("id", "<u8"),
        ("topology", "<u2"),
        ("pattern", "<u2"),
        ("repairs", "u1"),
        ("flags", "u1"),
    ]
)
HOME = np.dtype([("offset", "<u4"), ("date", "<u2")])
HEADER = struct.pack("<4sIII", b"RGC1", 1, GROUPS, HOMES)


def pages(root, files, magic):
    for f in files:
        raw = g.clock.checked(root / f["path"], f["sha256"])
        require(len(raw) == f["bytes"], "compressed length")
        data = gzip.decompress(raw)
        require(
            data[:4] == magic and struct.unpack_from("<II", data, 4) == (1, f["count"]),
            "page header",
        )
        yield f, data


def build(root, ticks):
    """Join forward row pages and the separate reverse directory by native order."""
    require(
        ticks.dtype == np.dtype("<u2")
        and ticks.shape == (g.N,)
        and sha256(ticks).hexdigest() == g.CENTRAL,
        "central digest",
    )
    g.clock.checked(g.BASE / "receipts" / g.NAME / "manifest.json", g.PIN)
    doc = json.loads(g.clock.checked(root / "collective.json", SOURCE))
    require(doc["manifest_sha256"] == g.PIN and doc["run"] == g.NAME, "source")
    fwd = []
    members = []
    reverse = []
    pos = 0
    for f, data in pages(root, doc["index"]["groups"], b"LDCG"):
        n = f["count"]
        require(
            f["first"] == pos and struct.unpack_from("<I", data, 12)[0] == f["homes"],
            "group page order",
        )
        pos += n
        fwd.append(
            np.frombuffer(data, "<u4,<u4,u1,u1,u1,u1,<u2,<u2,V8", offset=16, count=n)
        )
        rows = np.frombuffer(data, "<u4", offset=16 + 24 * n)
        require(len(rows) == f["homes"], "home count")
        members.append(rows)
    for f, data in pages(root, doc["index"]["homes"], b"LDCH"):
        homes = np.frombuffer(data, "<u4", offset=12).reshape(2, -1)
        require(
            homes.shape[1] == f["count"]
            and (homes[0, 0], homes[0, -1]) == (f["first_offset"], f["last_offset"]),
            "reverse page",
        )
        reverse.append(homes)
    rows = np.concatenate(members)
    header = np.concatenate(fwd)
    keys, owner = np.hstack(reverse)
    require(
        len(rows) == len(keys) == HOMES
        and len(header) == GROUPS
        and np.max(rows) < g.N,
        "extent",
    )
    order = np.argsort(rows)
    require(
        (rows[order][1:] > rows[order][:-1]) & (keys[1:] > keys[:-1]), "nonunique home"
    )
    groups = np.empty(GROUPS, dtype=GROUP)
    groups["id"] = 3 * header["f1"].astype(np.uint64) + header["f2"]
    groups["repairs"], groups["flags"] = header["f3"], header["f5"]
    groups["topology"], groups["pattern"] = header["f6"], header["f7"]
    homes = np.empty(HOMES, dtype=HOME)
    homes["offset"][order] = keys
    homes["date"] = ticks[rows]
    start = starts(groups)
    require(
        np.repeat(np.arange(GROUPS), 2 * groups["repairs"])[order] == owner,
        "inverse directory",
    )
    require(np.minimum.reduceat(rows, start) == header["f0"], "anchor row")
    require(header["f2"] < 3, "slot")
    for t in doc["topologies"]:
        mask = groups["topology"] == t["id"]
        require(
            np.sum(mask) == t["count"]
            and np.all(groups["repairs"][mask] == t["repairs"]),
            "topology",
        )
        rep = t["representative"]
        (j,) = np.flatnonzero(groups["id"] == rep["group"])
        idx = start[j] + np.arange(t["homes"])
        require(
            list(rows[idx]) == rep["rows"]
            and list(homes["offset"][idx]) == rep["offsets"],
            "representative",
        )
        # All group links are enrolled. Neighbouring first dates differ by at most
        # one even after clipping a missing arrival to T+1.
        d = np.minimum(
            homes["date"][start[mask, None] + np.arange(t["homes"])], g.T + 1
        ).astype(int)
        i, j = np.array(t["strict"] + t["quiet"]).T
        require(np.abs(d[:, i] - d[:, j]) <= 1, "enrolled edge")
    return HEADER + groups.tobytes() + homes.tobytes()


def starts(groups):
    return np.cumsum(2 * groups["repairs"], dtype=np.int64) - 2 * groups["repairs"]


def unpack(data):
    require(
        data.startswith(HEADER)
        and len(data) == len(HEADER) + GROUPS * GROUP.itemsize + HOMES * HOME.itemsize,
        "length or format",
    )
    groups = np.frombuffer(data, GROUP, count=GROUPS, offset=len(HEADER))
    homes = np.frombuffer(data, HOME, offset=len(HEADER) + GROUPS * GROUP.itemsize)
    require(
        (groups["repairs"] >= 3) & (groups["repairs"] <= 8) & (groups["flags"] < 16),
        "group size or flags",
    )
    require(2 * int(groups["repairs"].sum()) == HOMES, "repair count")
    start = starts(groups)
    anchor = np.minimum.reduceat(homes["offset"], start)
    require(groups["id"] // 3 == anchor, "anchor offset")
    require(np.unique(homes["offset"]).size == HOMES, "duplicate membership")
    require((homes["date"] <= g.T) | (homes["date"] == g.MISS), "receipt date")
    return groups, homes, start


def anchor_indices(groups, homes):
    return np.flatnonzero(
        homes["offset"] == np.repeat(groups["id"] // 3, 2 * groups["repairs"])
    )


def summary(data):
    groups, homes, start = unpack(data)
    dates = homes["date"].astype(int)
    anchor = dates[anchor_indices(groups, homes)]
    lo = np.minimum.reduceat(dates, start)
    hi = np.maximum.reduceat(dates, start)
    valid = (dates > 0) & (dates < g.T)
    all_valid = np.logical_and.reduceat(valid, start)
    any_valid = np.logical_or.reduceat(valid, start)
    spread = hi - lo
    covers = groups["flags"] & 3 != 0
    all2 = all_valid & (hi <= g.T // 2)
    some2 = np.logical_or.reduceat(valid & (dates <= g.T // 2), start)

    def stats(mask):
        def count(cond):
            return int(np.count_nonzero(mask & cond))

        return dict(
            groups=int(mask.sum()),
            open=count(covers),
            all_centres=count(all_valid),
            some_only=count(any_valid & ~all_valid),
            some_only_without_anchor=count(any_valid & ~all_valid & (anchor >= g.T)),
            none=count(~any_valid),
            same_date_all=count(all_valid & (lo == hi)),
            different_dates_all=count(all_valid & (lo != hi)),
            within_one_percent=count(all_valid & (100 * spread <= g.T - hi)),
            at_least_double=count(all_valid & (spread >= g.T - hi)),
            mass_at_twice_radius_all=count(all2),
            mass_at_twice_radius_some_only=count(~all2 & some2),
        )

    ids = groups["id"]
    best = max(np.flatnonzero(all_valid), key=lambda i: (g.T - lo[i]) / (g.T - hi[i]))
    require(
        (g.T - lo[best]) * (g.T - hi[all_valid])
        >= (g.T - lo[all_valid]) * (g.T - hi[best]),
        "worst ratio",
    )
    return dict(
        release="20261203-electric-seams-v1",
        run=g.NAME,
        manifest_sha256=g.PIN,
        central_sha256=g.CENTRAL,
        collective_sha256=SOURCE,
        sha256=sha256(data).hexdigest(),
        observer_zero=1597151118,
        horizon=g.T,
        scope="Distinct hypothetical centres. No inferred source identity, weight or mass.",
        anchors=g.summarize(np.bincount(anchor, minlength=65536)),
        all_homes=g.summarize(np.bincount(dates, minlength=65536)),
        sensitivity=stats(np.ones(len(groups), bool)),
        by_repairs={str(n): stats(groups["repairs"] == n) for n in range(3, 9)},
        open_only=stats(covers),
        largest_excess_ratio=dict(
            group=int(ids[best]), earliest=int(lo[best]), latest=int(hi[best])
        ),
        first_mixed=int(ids[np.flatnonzero(any_valid & ~all_valid)[0]]),
        measured_gravitational_masses=0,
    )


def read(data, *, group=None, home=None):
    groups, homes, start = unpack(data)
    if (group is None) == (home is None):
        raise ValueError("Supply one group or member home")
    if home is not None:
        hits = np.flatnonzero(homes["offset"] == home)
        require(len(hits) == 1, "unknown member home")
        i = int(start.searchsorted(hits[0], side="right") - 1)
    else:
        hits = np.flatnonzero(groups["id"] == group)
        require(len(hits) == 1, "unknown collective group")
        i = int(hits[0])
    row = groups[i]
    anchor = int(row["id"]) // 3

    def record(member):
        k, d = map(int, member)
        limit = 1 + Fraction(1, g.T - d) if 0 < d < g.T else None
        result = g.report(d)
        result["assumptions"] = (
            "See collective_index.md. This member alone as hypothetical centre, no attribution to the group."
        )
        return dict(
            home=k,
            anchor=k == anchor,
            lapse_upper=str(limit) if limit else None,
            **result,
        )

    items = [record(m) for m in homes[start[i] : start[i] + 2 * int(row["repairs"])]]
    dates = [r["observer_zero_receipt"] for r in items if r["lapse_upper"]]
    sensitivity = None
    if len(dates) == len(items):
        sensitivity = str(Fraction(g.T - min(dates), g.T - max(dates)))
    return dict(
        collective_sha256=SOURCE,
        anchor_lapse_upper=next(r["lapse_upper"] for r in items if r["anchor"]),
        excess_allowance_ratio=sensitivity,
        group=int(row["id"]),
        repairs=int(row["repairs"]),
        flags=int(row["flags"]),
        open=bool(row["flags"] & 3),
        topology=int(row["topology"]),
        pattern=int(row["pattern"]),
        anchor=anchor,
        anchor_slot=int(row["id"]) % 3,
        centres=items,
        measured_gravitational_mass=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", type=int)
    parser.add_argument("--home", type=int)
    parser.add_argument(
        "--catalogue", type=Path, help="Directory containing collective.json"
    )
    parser.add_argument(
        "--dates", type=Path, help="Optional authenticated raw central projection"
    )
    parser.add_argument("--output", type=Path, help="New file for a rebuild")
    args = parser.parse_args()
    if args.catalogue:
        if not args.output:
            parser.error("Supply a new --output path")
        dates = (
            np.memmap(args.dates, dtype="<u2", mode="r") if args.dates else g.project()
        )
        raw = build(args.catalogue, dates)
        meta = summary(raw)
        require(
            meta == json.loads(OUT.read_bytes()) and meta["sha256"] == PIN,
            "changed build",
        )
        with args.output.open("xb") as out:
            out.write(raw)
    else:
        meta = json.loads(OUT.read_bytes())
        raw = g.clock.checked(DATA, PIN)
        require(meta == summary(raw), "invalid summary")
    if args.group is not None or args.home is not None:
        meta = read(raw, group=args.group, home=args.home)
    print(json.dumps(meta, indent=2))
