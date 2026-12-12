"""Independently count native routes and invert the exported observer directory."""

import argparse
from contextlib import ExitStack
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import zlib

import numpy as np

HERE = Path(__file__).resolve().parent
RUN = "level202-r7904"
RELEASE = "20261203-electric-seams-v1"
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
DEFAULT = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations"
)
CLASSES = (
    "held_vacancy",
    "held_single",
    "held_double",
    "formed_vacancy",
    "formed_single",
    "formed_double",
    "own_partner",
)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def verified(path, digest):
    h = sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(2**22):
            h.update(chunk)
    check(h.hexdigest() == digest, "Wrong digest for " + path.name)


def receipt(name):
    obj = json.loads((HERE.parent / (name + ".json")).read_bytes())
    check(
        (obj["run"], obj["release"], obj["manifest_sha256"]) == (RUN, RELEASE, PIN),
        "Wrong receipt",
    )
    return obj


def audit_routes(data):
    counts = receipt("observer-census")
    repeats = receipt("repeats")
    lines = iter(data.strip().splitlines())

    def read():
        return list(map(int, next(lines).split()))

    for group, names in (
        ("primary", "strict quiet abstained moving"),
        (
            "one_reporting_end",
            "primary_slots strict_slots booked_slots moving_booked_slots",
        ),
        (
            "booked",
            "total moving neither_formed neither_moving original_partner formed_third "
            "held_singles held_singles_equal outward_false_negative outward_false_positive",
        ),
    ):
        check(
            read() == [counts[group][k] for k in names.split()],
            "Independent count differs for " + group,
        )
    totals = counts["booked"]
    check(
        totals["neither_formed"] == totals["no_station"]
        and totals["neither_moving"] == totals["no_station_moving"],
        "Unexpected index overlap",
    )
    shared = [(-3, 0), (0, -3)]
    supported = []
    for src in [(-3, 0, 1), (-3, 0)]:
        for dst in [(0,), (-3, 0, 1), (-3,)]:
            supported.append(list(product(src, dst)))
    supported.append(shared)
    for shot in range(3):
        for name, expected in zip(CLASSES, supported):
            panel = read()
            observed = {(k // 5 - 3, k % 5 - 3): v for k, v in enumerate(panel) if v}
            result = repeats["booked"][name]
            check(
                sorted(observed)
                == expected
                == list(map(tuple, result["allowed_settled_charges"])),
                f"Sharp support changed on {name}, shot {shot}",
            )
            check(
                [observed[p] for p in expected] == result["counts_each_shot"][shot],
                f"Sharp frequencies differ on {name}, shot {shot}",
            )
    for field in ["nonzero_on_0_to_3_shots", "distinct_transfers_1_to_3"]:
        family = []
        for name in CLASSES:
            family.append(read())
            check(
                family[-1] == repeats["booked"][name][field],
                "Recurrence differs for " + name,
            )
        check(
            np.sum(family, axis=0).tolist() == repeats[field],
            "Incorrect recurrence total",
        )
    check(next(lines, None) is None, "Unexpected output")
    print(
        totals["total"],
        "bookings. All three 27-cell charge panels and category recurrences verified.",
    )


def audit_journal(folder, material, path, manifest):
    index = json.loads((folder / "index.json").read_bytes())
    facts = receipt("journal")
    check(
        index["manifest_sha256"] == PIN
        and all(index[k] == v for k, v in facts.items()),
        "Browser and journal identities differ",
    )
    n = manifest["owners"]
    keys = np.memmap(material / "keys.u64", mode="r", dtype="<u8", shape=n)
    rows = np.memmap(material / "rows.u8", mode="r", dtype="u1", shape=(n, 48))
    core = np.memmap(material / "core-mask.u8", mode="r", dtype="u1", shape=n)
    check(np.array_equal(index["first"], keys[:: index["block"]]), "Wrong block starts")
    for name, width in index["widths"].items():
        with (material / name).open("rb") as source:
            h = sha256()
            for digest in index["blocks"][name]:
                data = source.read(width * index["block"])
                check(
                    data and sha256(data).hexdigest() == digest,
                    "Browser block hash mismatch",
                )
                h.update(data)
            expected = manifest["files"][RUN + "/material/" + name]["sha256"]
            check(
                not source.read(1) and h.hexdigest() == expected,
                "Incorrect browser table",
            )
    previous_key = previous_version = total = 0
    verified(path, manifest["files"][manifest["journal"]]["sha256"])
    rebuilt = sha256()
    loads = np.zeros(3, dtype=np.int64)
    with ZipFile(path) as z, ExitStack() as stack:
        streams = []
        for name in ("offset_delta", "version_delta", "port_and_load"):
            stream = stack.enter_context(z.open(name + ".npy"))
            version = np.lib.format.read_magic(stream)
            read_header = (
                np.lib.format.read_array_header_1_0
                if version == (1, 0)
                else np.lib.format.read_array_header_2_0
            )
            read_header(stream)
            streams.append(stream)
        for i, digest in enumerate(index["arrivals"]):
            delta = zlib.decompress((folder / f"{i}.bin").read_bytes(), wbits=31)
            check(sha256(delta).hexdigest() == digest, "Changed arrival block")
            words = np.add.accumulate(
                np.frombuffer(delta, dtype="<u2"), dtype=np.uint32
            ).astype("<u2")
            rebuilt.update(words)
            pos = np.flatnonzero(words != 65535)
            if not len(pos):
                continue
            ids = i * index["chunk"] + pos
            check(np.all(core[ids] == 1), "Arrival outside the reporting region")
            native = keys[ids]
            versions = (words[pos] // 4).astype("<i4")
            values = (4 * (words[pos] % 4) + rows[ids, 0]).astype("u1")
            loads += np.bincount(rows[ids, 0], minlength=3)
            payloads = (
                np.diff(native, prepend=np.uint64(previous_key)).astype("<u8"),
                np.diff(versions, prepend=previous_version).astype("<i4"),
                values,
            )
            for stream, expected in zip(streams, payloads):
                check(
                    stream.read(expected.nbytes) == expected.tobytes(),
                    "Journal failed round trip",
                )
            previous_key = int(native[-1])
            previous_version = int(versions[-1])
            total += len(ids)
        check(all(not s.read(1) for s in streams), "Omitted journal tail")
    check(
        total == facts["first_arrivals"]
        and loads.tolist() == facts["initial_loads"]
        and rebuilt.hexdigest() == facts["arrival_table_sha256"],
        "Journal totals differ",
    )
    print(
        total,
        "first arrivals. Recovered every original offset delta, version delta and port/load byte.",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=DEFAULT)
    parser.add_argument("--material", type=Path)
    parser.add_argument(
        "--directory", type=Path, help="Browser directory exported by address.py"
    )
    parser.add_argument("--journal-only", action="store_true")
    args = parser.parse_args()
    if args.journal_only and not args.directory:
        parser.error("--journal-only requires --directory")
    path = args.archive / RUN / "manifest.json"
    verified(path, PIN)
    m = json.loads(path.read_bytes())
    folder = args.material or path.parent / "material"
    if args.directory:
        audit_journal(args.directory, folder, args.archive / m["journal"], m)
    if not args.journal_only:
        for name in (
            "keys.u64",
            "core-mask.u8",
            "neighbors.u32",
            "rows.u8",
            "electric.i8",
        ):
            verified(folder / name, m["files"][RUN + "/material/" + name]["sha256"])
        with TemporaryDirectory() as tmp:
            exe = Path(tmp) / "audit"
            libs = [] if sys.platform == "darwin" else ["-lcrypto"]
            subprocess.run(
                ["c++", "-O3", "-std=c++17", HERE / "counts.cpp", "-o", exe, *libs],
                check=True,
            )
            out = subprocess.check_output(
                [exe, folder, str(m["owners"]), str(m["seed"])], text=True
            )
        audit_routes(out)


if __name__ == "__main__":
    main()
