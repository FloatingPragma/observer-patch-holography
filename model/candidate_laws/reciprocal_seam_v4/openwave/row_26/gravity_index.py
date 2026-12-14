"""Join Level 202 first receipts to the v4 catalogue without fitting a pull."""

import argparse
from fractions import Fraction as F
from functools import lru_cache
import gzip
import struct
from hashlib import sha256
import json
from pathlib import Path
import zlib

import numpy as np

from . import catalogue_clock as clock
from ..rest_reference.energy_build import authenticate
from ..rest_reference.eligible import BASE, HERE, N, PIN, require
from ..rest_reference import contact_coverage as contacts, energy_index as energy
from ..slice202.ranges import packed_blocks
from ..row_02.guide import MOUNT

OUT = Path(__file__).with_suffix(".json")
T = 13952
MISS = 65535
NAME = "level202-r13952"


def project(archive=MOUNT):
    raw = (BASE / "receipts" / NAME / "manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == PIN, "manifest")
    doc = json.loads(raw)
    require(doc["last_exact_version"] == T and doc["owners"] == N, "horizon")
    for name in ["material/keys.u64", "level202-central-journal.npz"]:
        authenticate(archive / name, doc["files"][NAME + "/" + name])
    # Process sorted offsets in increasing blocks to keep external disk reads local.
    keys = np.memmap(archive / "material/keys.u64", dtype="<u8", mode="r")
    require(len(keys) == N, "key extent")
    ticks = np.full(N, MISS, dtype="<u2")
    start = 0
    for ids, d, _ in packed_blocks(
        archive / "level202-central-journal.npz", doc["origin_count"]
    ):
        stop = int(keys.searchsorted(ids[-1], "right"))
        loc = start + keys[start:stop].searchsorted(ids)
        require(loc[-1] < stop and np.all(keys[loc] == ids), "unknown home")
        require((d >= 0) & (d <= T) & ((d == 0) == (ids == 1597151118)), "bad tick")
        ticks[loc] = d
        start = stop
    require(np.count_nonzero(ticks != MISS) == doc["origin_count"], "coverage")
    return ticks


CENTRAL = "e843b84da987cb5ebf5d546de3a4ad10bec8bc3d49ebfca82c929c5a060e450a"


def twice_radius(d):
    if not 1 <= d < T:
        return None
    u = 1 + F(1, T - d)
    h = (u * u - 1) / (u * u - F(1, 2))
    return h, d * h / 4 if 2 * d <= T else None


@lru_cache
def ceilings():
    return [None] * 4 + [clock.bound(d)["mass_length_upper"] for d in range(4, T)]


def summarize(hist):
    require(hist[T + 1 : MISS].sum() == 0, "unrecognized date")
    return dict(
        count=int(hist.sum()),
        unheard=int(hist[MISS]),
        home=int(hist[0]),
        last_only=int(hist[T]),
        twice_radius_compactness=int(hist[1:T].sum()),
        twice_radius_mass_length=int(hist[1 : T // 2 + 1].sum()),
        neighbour_mass_length=int(hist[4:T].sum()),
        neighbour_ceiling_below_millitick=int(hist[indices()].sum()),
    )


@lru_cache
def indices():
    return np.array([j for j, t in enumerate(ceilings()) if t and t < F(1, 1000)])


def dates(data, g, ticks):
    last = -1
    for offset, size, n, digest in g["pages"]:
        page = data[offset : offset + size]
        require(sha256(page).hexdigest() == digest, "page digest")
        raw = np.frombuffer(gzip.decompress(page), "u1").reshape(4, n)
        codes = np.cumsum(raw.T.copy().view("<u4").ravel(), dtype=np.uint64)
        require(
            last < int(codes[0])
            and codes[-1] < 3 * N
            and np.all(codes[1:] > codes[:-1]),
            "order",
        )
        last = int(codes[-1])
        yield ticks[codes // 3]


def write_group(stream, parts, group):
    # Hash raw dates so different compressor versions are interchangeable.
    hist = np.zeros(65536, np.int64)
    digest = sha256()
    for d in parts:
        raw = np.asarray(d, dtype="<u2")
        hist += np.bincount(raw, minlength=65536)
        digest.update(raw)
        delta = np.diff(raw, prepend=np.uint16(0))
        payload = zlib.compress(delta.view("u1").reshape(-1, 2).T.tobytes(), 1)
        stream.write(struct.pack("<II", raw.size, len(payload)))
        stream.write(payload)
    require(int(hist.sum()) == group["count"], "group length")
    return dict(**summarize(hist), sha256=digest.hexdigest())


def build(ticks, work, directory, output):
    require(
        len(ticks) == N and sha256(ticks).hexdigest() == CENTRAL, "central projection"
    )
    contacts.verify(directory)
    directory = json.loads(directory.read_bytes())
    for k in ["contacts", "footprints"]:
        authenticate(work / (k + ".bin"), directory[k])
    meta = json.loads(clock.checked(HERE / "energy_index.json", clock.INDEX))
    table = clock.checked(HERE / "energy_index.bin", meta["sha256"])
    eligible = clock.checked(
        work / "eligible.bin",
        json.loads((HERE / "eligible.json").read_bytes())["issuer_index"]["sha256"],
    )
    issuers = np.frombuffer(eligible, "<u4")
    out = {}
    summary = {}
    for family in ("shape", "release", "contact"):
        if family == "release":
            groups = {
                k: v for k, v in meta["groups"].items() if k.startswith("release/")
            }
            start = 0
        else:
            groups = (
                directory["groups"]
                if family == "contact"
                else {"shape/" + str(c["id"]): c for c in directory["classes"]}
            )
            data = (
                work / ("contacts.bin" if family == "contact" else "footprints.bin")
            ).read_bytes()
        with (output / (family + ".bin")).open("wb") as stream:
            for name, g in groups.items():
                if family == "release":
                    r = energy.release_rows(table, g)
                    cols = r[:, 5].view("<i4")
                    part = ticks[issuers[start : start + len(r)]]
                    require(
                        np.where(cols < 0, MISS, cols // 16) == part, "issuer order"
                    )
                    start += len(r)
                    parts = [part]
                else:
                    parts = dates(data, g, ticks)
                out[name] = dict(family=family, **write_group(stream, parts, g))
        subset = [r for r in out.values() if r["family"] == family]
        summary[family] = {
            key: sum(g[key] for g in subset)
            for key, value in subset[0].items()
            if isinstance(value, int)
        }
        print(family, summary[family], flush=True)
    return dict(
        manifest_sha256=PIN,
        directory_sha256=contacts.DIGEST,
        central_dates_sha256=CENTRAL,
        scope="One hypothetical centre at each directory anchor. Groups overlap. Primary receipt counts only.",
        observer_zero=1597151118,
        horizon=T,
        summary=summary,
        groups=out,
        measured_gravitational_masses=0,
    )


def read_group(stream, group, *, decode=True):
    count = 0
    while count < group["count"]:
        header = stream.read(8)
        require(len(header) == 8, "missing page")
        n, length = struct.unpack("<II", header)
        require(0 < n <= 65536 and 0 < length <= 2 * n + 256, "invalid header")
        count += n
        require(count <= group["count"], "overlong group")
        if not decode:
            stream.seek(length, 1)
            continue
        raw = zlib.decompress(stream.read(length))
        require(len(raw) == 2 * n, "truncated page")
        delta = np.frombuffer(raw, "u1").reshape(2, n).T.copy().view("<u2")
        yield np.cumsum(delta.ravel(), dtype="<u2")


def check_group(stream, group, entry=None):
    digest = sha256()
    hist = np.zeros(65536, np.int64)
    start = 0
    tick = None
    for page in read_group(stream, group):
        hist += np.bincount(page, minlength=65536)
        digest.update(page)
        if entry is not None and start < entry <= start + len(page):
            tick = int(page[entry - start - 1])
        start += len(page)
    require(digest.hexdigest() == group["sha256"], "corrupt catalogue group")
    require(
        dict(family=group["family"], sha256=digest.hexdigest(), **summarize(hist))
        == group,
        "catalogue totals",
    )
    return tick


def report(date):
    if date == MISS:
        reason = "No receipt in observer 0's certified prefix"
    elif date == 0:
        reason = "Observer 0 cannot also be a separate exterior observer"
    elif date == T:
        reason = "No remaining clock interval in this prefix"
    else:
        reason = None
    pair = twice_radius(date)
    local = clock.bound(date)

    def ratio(x):
        return None if x is None else str(x)

    return dict(
        observer_zero_receipt=None if date == MISS else date,
        primary_only=True,
        exclusion=reason,
        if_static_vacuum_and_receiver_at_least_twice_rim=dict(
            compactness_upper=ratio(pair[0]) if pair else None,
            mass_length_upper=ratio(pair[1]) if pair else None,
        ),
        if_static_vacuum_and_enrolled_neighbour_outside_rim=dict(
            compactness_upper=ratio(local["compactness_upper"]) if local else None,
            mass_length_upper=ratio(local["mass_length_upper"]) if local else None,
        ),
        mass_length_unit="light travel in one proper tick at observer 0",
        assumptions="See gravity_index.md. Anchor as centre, exact optical order, stationary equal proper ticks and monotone lapse. No attribution to a later release.",
        measured_gravitational_mass=None,
        excitation_rest_mass=None,
    )


def read(data, families=("shape", "release"), key=None):
    meta = json.loads(OUT.read_bytes())
    require(
        meta["manifest_sha256"] == PIN
        and meta["directory_sha256"] == contacts.DIGEST
        and meta["central_dates_sha256"] == CENTRAL,
        "wrong catalogue",
    )
    groups = meta["groups"]
    if key:
        name, idx = key
        if (
            name not in groups
            or type(idx) is not int
            or not 1 <= idx <= groups[name]["count"]
        ):
            raise ValueError("Invalid catalogue address")
        families = [groups[name]["family"]]
    for family in families:
        with (data / (family + ".bin")).open("rb") as source:
            for k, g in groups.items():
                if g["family"] != family:
                    continue
                if key and k != name:
                    for _ in read_group(source, g, decode=False):
                        pass
                    continue
                tick = check_group(source, g, idx if key else None)
                if key:
                    return dict(group=k, entry=idx, **report(tick))
            require(not source.read(1), "trailing data")
    return {f: meta["summary"][f] for f in families}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=OUT.parent / "gravity_dates")
    parser.add_argument("--group")
    parser.add_argument("--entry", type=int)
    parser.add_argument("--include-contacts", action="store_true")
    parser.add_argument(
        "--rebuild", type=Path, help="New output directory for all three family files"
    )
    parser.add_argument("--directory", type=Path)
    parser.add_argument("--work", type=Path)
    parser.add_argument("--archive", type=Path, default=MOUNT)
    args = parser.parse_args()
    if args.rebuild:
        if not args.work or not args.directory:
            parser.error("Supply --work and --directory to rebuild")
        args.rebuild.mkdir(parents=True, exist_ok=False)
        result = build(project(args.archive), args.work, args.directory, args.rebuild)
        require(result == json.loads(OUT.read_bytes()), "rebuild diverges")
        args.data = args.rebuild
        args.include_contacts = True
    if (args.group is None) != (args.entry is None):
        parser.error("Supply both group and entry")
    families = ["shape", "release"] + (["contact"] if args.include_contacts else [])
    print(
        json.dumps(
            read(args.data, families, (args.group, args.entry) if args.group else None),
            indent=2,
        )
    )
