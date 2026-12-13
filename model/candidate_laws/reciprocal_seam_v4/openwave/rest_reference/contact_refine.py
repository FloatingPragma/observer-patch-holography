"""Refine archived Level 202 contact classes from paired home load and charge."""

import argparse
from functools import lru_cache
from gzip import decompress
from hashlib import file_digest, sha256
import json
from operator import index
from pathlib import Path

import numpy as np

from . import contact_coverage as table
from .eligible import N, PIN

HERE = Path(__file__).parent
LOCAL = HERE.parent / "slice202/receipts/level202-r13952"
THIRD = "formed_to_third/-3"
NEUTRAL = "formed_to_third/0"
HELD = "held_to_nonsingle/0"
MASKS = {
    THIRD: ("UL", "contact_refine.bin"),
    NEUTRAL: ("UV", "contact_neutral.bin"),
    HELD: ("UV", "contact_held.bin"),
}


def require(condition, what):
    if not np.all(condition):
        raise ValueError(what)


def digest(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def specs(source):
    raw = (source / "manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == PIN, "manifest")
    data = json.loads(raw)
    require(data["owners"] == N, "home count")
    return {
        k.split("/")[-1]: v
        for k, v in data["files"].items()
        if k.startswith("level202-r13952/material/")
    }


def project(source, homes):
    """One consecutive pass over each large file. No assignment of colour."""
    files = specs(source)
    with homes.open("xb") as out:
        out.truncate(2 * N)
    data = np.memmap(homes, "i1", "r+", shape=(N, 2))
    for col, (name, width, slot) in enumerate(
        (("rows.u8", 48, 1), ("electric.i8", 8, 6))
    ):
        spec = files[name]
        require(spec["bytes"] == N * width, name)
        h = sha256()
        with (source / "material" / name).open("rb") as handle:
            i = 0
            while chunk := handle.read(width * (1 << 20)):
                h.update(chunk)
                v = np.frombuffer(chunk, "i1").reshape(-1, width)[:, slot]
                data[i : i + len(v), col] = v
                i += len(v)
            require(i == N and h.hexdigest() == spec["sha256"], name)
        data.flush()
        print("Verified", name, h.hexdigest(), flush=True)
    return digest(homes)


CODES = "VCULD"
IDENTITY = {
    letter: (load, table.Q[letter])
    for letter, load in zip(CODES, (0, 1, 1, 1, 2), strict=True)
}
MISSING = 255
BLOCK = 65536
HOME_DIGEST = "bcb6fda53fe47644204e25cb84875c487f59b209f19078b6237d04ab508fde11"
LINKS = {
    "neighbors.u32": "<u4",
    "reverse.u8": "u1",
    "core-mask.u8": "u1",
    "keys.u64": "<u8",
}


def packet(file, descriptor):
    """Reverse directory.py byte-lane transpose, delta coding and page reset."""
    start, length, n, h = descriptor
    file.seek(start)
    blob = file.read(length)
    require(sha256(blob).hexdigest() == h, "directory page digest")
    raw = np.frombuffer(decompress(blob), "u1").reshape(4, n).T.copy()
    codes = np.cumsum(raw.view("<u4").ravel(), dtype=np.uint64)
    require(
        len(codes) == n and 0 < n <= BLOCK and codes[-1] < 3 * N, "slot count or range"
    )
    require(codes[1:] > codes[:-1], "slot order")
    return codes.astype(np.uint32)


def label(homes, rows):
    """Map exactly the two published receipts at the requested reporting homes."""
    load, charge = homes[rows, 0], homes[rows, 1]
    require((load >= 0) & (load <= 2) & (charge >= -3) & (charge <= 1), "record range")
    aliases = np.full((3, 5), MISSING, "u1")
    for i, name in enumerate(CODES):
        name_load, q = IDENTITY[name]
        aliases[name_load, q + 3] = i
    v = aliases[load, charge + 3]
    require(v != MISSING, "load and charge disagree")
    return v


def status(pair):
    if "D" in pair:
        return "double"
    a, b = pair
    if table.Q[a] != table.Q[b]:
        return "charge"
    return "load_only" if a != b else "same_readings"


def summarize(hist):
    counts = {k: 0 for k in ("charge", "load_only", "double", "same_readings")}
    for pair, n in hist.items():
        counts[status(pair)] += n
    return dict(
        count=sum(hist.values()),
        eligible=counts["charge"] + counts["load_only"],
        **counts,
    )


def entries(paths, verify=False):
    """Read-only local views of fixed-width graph columns and home records."""
    links, homes = paths
    files = specs(LOCAL)
    views = []
    for name, dtype in LINKS.items():
        path = links / name
        require(path.stat().st_size == files[name]["bytes"], name)
        if verify:
            require(digest(path) == files[name]["sha256"], name)
        views.append(np.memmap(path, dtype, "r"))
    require(homes.stat().st_size == 2 * N, "projection size")
    return (*views, np.memmap(homes, "i1", "r", shape=(N, 2)))


def packet_rows(views, codes, group):
    neighbors, reverse, core, _, homes = views
    a = codes // 3
    b = neighbors[codes]
    back = reverse[codes]
    require((b < N) & (b != a) & (back < 3) & (core[a] == 1), "owner range or core")
    peer = 3 * b + back
    require((neighbors[peer] == a) & (reverse[peer] == codes % 3), "reciprocity")
    require(core[b] == (0 if group == "boundary" else 1), "other core")
    if group == "boundary":
        return a, b, label(homes, a)
    if group in ("abstained", "quiet") or group.startswith("strict/"):
        require(a < b, "primary orientation")
    return a, b, 5 * label(homes, a) + label(homes, b)


def group_hist(group, bins):
    if group == "boundary":
        return {c: int(bins[i]) for i, c in enumerate(CODES)}
    return {
        a + b: int(bins[5 * i + j])
        for i, a in enumerate(CODES)
        for j, b in enumerate(CODES)
    }


def scan(group, pages, file, views):
    bins = np.zeros(25, dtype=np.int64)
    previous = -1
    keep = []
    for desc in pages:
        codes = packet(file, desc)
        require(codes[0] > previous, "page order")
        previous = int(codes[-1])
        _, _, p = packet_rows(views, codes, group)
        bins += np.bincount(p, minlength=25)
        if group in MASKS:
            (a, b), _ = MASKS[group]
            keep.append(p == 5 * CODES.index(a) + CODES.index(b))
    hist = group_hist(group, bins)
    require(sum(hist.values()) == table.COUNTS[group], group)
    if group in ("abstained", "boundary"):
        return dict(
            count=sum(hist.values()),
            eligible=0,
            reason=table.route(group, 0)["reason"],
            histogram=hist,
        ), None
    family = group.partition("/")[0]
    if family in table.SETS:
        allowed = table.route(group, 0)["launches"]
    elif family == "strict":
        allowed = {"strict/3": ["UL"], "strict/-3": ["LU"], "strict/0": ["UL", "LU"]}[
            group
        ]
    else:
        require(group == "quiet", "unknown group")
        allowed = hist
    require(all(k in allowed for k, v in hist.items() if v), group)
    return dict(**summarize(hist), histogram=hist), np.packbits(
        np.concatenate(keep), bitorder="little"
    ).tobytes() if keep else None


def totals(groups):
    def by(predicate):
        members = [g for name, g in groups.items() if predicate(name)]
        return {
            k: sum(g[k] for g in members)
            for k in (
                "count",
                "charge",
                "load_only",
                "eligible",
                "double",
                "same_readings",
            )
        }

    return dict(
        bookings=by(lambda k: k.partition("/")[0] in table.SETS),
        strict_and_quiet=by(lambda k: k == "quiet" or k.startswith("strict/")),
        bookings_in_quiet=by(
            lambda k: k.partition("/")[0] in table.SETS
            and not k.startswith("formed_to_partner/")
        ),
    )


def build(directory, contacts, links, homes):
    table.verify(directory)
    d = json.loads(directory.read_bytes())
    require(d["page_size"] == BLOCK, "page size")
    require(digest(contacts) == d["contacts"]["sha256"], "contacts")
    require(digest(homes) == HOME_DIGEST, "home projection")
    views = entries((links, homes), True)
    groups, bits = {}, {}
    with contacts.open("rb") as file:
        for group in (*MASKS, *[g for g in d["groups"] if g not in MASKS]):
            groups[group], mask = scan(group, d["groups"][group]["pages"], file, views)
            if mask is not None:
                bits[group] = mask
            if group in (*MASKS, "quiet"):
                print(group, groups[group], flush=True)
    files = specs(LOCAL)
    core = views[2]
    core_hist = np.zeros(5, dtype=np.int64)
    for i in range(0, N, 1 << 20):
        rows = i + np.flatnonzero(core[i : i + (1 << 20)] == 1)
        core_hist += np.bincount(label(views[-1], rows), minlength=5)
    r = dict(
        manifest_sha256=PIN,
        directory_sha256=table.DIGEST,
        reporting_homes={c: int(core_hist[i]) for i, c in enumerate(CODES)},
        contacts_sha256=d["contacts"]["sha256"],
        material_sha256={
            k: files[k]["sha256"] for k in (*LINKS, "rows.u8", "electric.i8")
        },
        homes_sha256=digest(homes),
        masks={
            k: dict(
                sha256=sha256(v).hexdigest(),
                bytes=len(v),
                filename=MASKS[k][1],
                match=MASKS[k][0],
            )
            for k, v in bits.items()
        },
        symbols={k: list(v) for k, v in IDENTITY.items()},
        groups=groups,
        **totals(groups),
        absolute_rest_energy=None,
    )
    return r, bits


RECEIPT = Path(__file__).with_suffix(".json")


def read_masks():
    return {group: (HERE / file).read_bytes() for group, (_, file) in MASKS.items()}


def verify(r, bits):
    files = specs(LOCAL)
    require(
        r["manifest_sha256"] == PIN and r["directory_sha256"] == table.DIGEST, "inputs"
    )
    require(
        r["material_sha256"]
        == {k: files[k]["sha256"] for k in (*LINKS, "rows.u8", "electric.i8")},
        "material receipts",
    )
    require(r["homes_sha256"] == HOME_DIGEST, "home projection")
    groups = r["groups"]
    require(
        {k: g["count"] for k, g in groups.items()} == table.COUNTS, "directory groups"
    )
    incidences = {c: 0 for c in CODES}
    for name, g in groups.items():
        hist = g["histogram"]
        require(sum(hist.values()) == g["count"], name)
        if name.partition("/")[0] not in table.SETS:
            for pair, n in hist.items():
                for c in pair:
                    incidences[c] += n
        if name in ("abstained", "boundary"):
            require(g["eligible"] == 0 and bool(g["reason"]), "unpaired control")
            continue
        require(g == dict(**summarize(hist), histogram=hist), name)
        routed = table.route(name, g["count"])
        require(
            routed["eligible_lower"] <= g["charge"] <= routed["eligible_upper"],
            "charge bound",
        )
    require(
        incidences == {c: 3 * n for c, n in r["reporting_homes"].items()},
        "three slots at every core home",
    )
    require(sum(incidences.values()) == 3 * 292008385, "core")
    for name, g in totals(groups).items():
        require(r[name] == g, name)
    for group, (pair, name) in MASKS.items():
        n = groups[group]["count"]
        data = bits[group]
        require(
            len(data) == (n + 7) // 8
            and r["masks"][group]
            == dict(
                sha256=sha256(data).hexdigest(),
                bytes=len(data),
                filename=name,
                match=pair,
            ),
            group + " digest",
        )
        values = np.unpackbits(np.frombuffer(data, "u1"), bitorder="little")
        require(
            not values[n:].any()
            and values.sum()
            == groups[group]["histogram"][pair]
            == groups[group]["eligible"],
            group + " mask",
        )


def read():
    r = json.loads(RECEIPT.read_bytes())
    verify(r, read_masks())
    return r


@lru_cache(maxsize=1)
def masks():
    bits = read_masks()
    verify(json.loads(RECEIPT.read_bytes()), bits)
    return bits


def selected(group, ordinal):
    i = index(ordinal)
    if not 0 <= i < table.COUNTS[group]:
        raise IndexError(i)
    return bool(masks()[group][i // 8] & (1 << (i % 8)))


def third_eligible(ordinal):
    """Zero-based LDC ordinal in formed_to_third/-3. True iff UL."""
    return selected(THIRD, ordinal)


def neutral_eligible(ordinal):
    """Zero-based LDC ordinal in formed_to_third/0. True iff UV."""
    return selected(NEUTRAL, ordinal)


def held_eligible(ordinal):
    """Zero-based LDC ordinal in held_to_nonsingle/0. True iff UV."""
    return selected(HELD, ordinal)


@lru_cache(maxsize=1)
def verified_views(links, homes, stamp):
    views = entries((links, homes), True)
    require(digest(homes) == read()["homes_sha256"], "projection")
    return views


def lookup(group, ordinal, directory, contacts, links, homes):
    """A single LDC entry, indexed from zero. Paths refer to local files."""
    i = index(ordinal)
    if not 0 <= i < table.COUNTS[group]:
        raise IndexError(i)
    table.verify(directory)
    page = json.loads(directory.read_bytes())["groups"][group]["pages"][i // BLOCK]
    stamp = tuple(
        (p.stat().st_mtime_ns, p.stat().st_size)
        for p in (homes, *(links / k for k in LINKS))
    )
    views = verified_views(links, homes, stamp)
    with contacts.open("rb") as file:
        code = packet(file, page)[i % BLOCK]
    a, b, p = packet_rows(views, np.array([code]), group)
    x, y = int(a[0]), int(b[0])
    labels = (
        CODES[int(p[0])]
        if group == "boundary"
        else CODES[int(p[0]) // 5] + CODES[int(p[0]) % 5]
    )
    mode = group if group in ("abstained", "boundary") else status(labels)
    if group in MASKS:
        require(
            selected(group, i) == (mode in ("charge", "load_only")),
            "ordinal and receiver disagree",
        )
    return dict(
        group=group,
        ordinal=i,
        rows=[x, y],
        offsets=[int(views[3][x]), int(views[3][y])],
        slots=[int(code % 3), int(views[1][code])],
        labels=labels,
        load_charge=[list(IDENTITY[c]) for c in labels],
        reader=mode,
        eligible=mode in ("charge", "load_only"),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("directory", "contacts", "links", "homes", "project"):
        parser.add_argument("--" + name, type=Path)
    parser.add_argument("--lookup", nargs=2, metavar=("GROUP", "ORDINAL"))
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    paths = (args.directory, args.contacts, args.links, args.homes)
    if not __debug__:
        parser.error("Enable assertions")
    if not any(paths) and not (args.project or args.lookup or args.write):
        read()
    elif not all(paths):
        parser.error("Supply --directory --contacts --links --homes")
    elif args.lookup:
        if args.write or args.project:
            parser.error("Lookup is read-only")
        print(json.dumps(lookup(args.lookup[0], int(args.lookup[1]), *paths)))
        return
    else:
        if args.project:
            print("Home projection", project(args.project, args.homes), flush=True)
        r, bits = build(*paths)
        verify(r, bits)
        if args.write:
            RECEIPT.write_text(json.dumps(r, indent=2, allow_nan=False) + "\n")
            for group, data in bits.items():
                (HERE / MASKS[group][1]).write_bytes(data)
        require(r == read() and bits == read_masks(), "receipt mismatch")
    print("Contact classifications and receiver masks verified")


if __name__ == "__main__":
    main()
