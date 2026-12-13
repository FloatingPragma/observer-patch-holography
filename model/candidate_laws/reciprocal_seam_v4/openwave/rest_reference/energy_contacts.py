"""Optional local five-bit index of ordered home readings on quiet and booked pairs."""

import argparse
from functools import lru_cache
import json
from pathlib import Path

import numpy as np

from . import contact_refine as ref
from .eligible import HERE, require, PIN

PATH = HERE / "private/energy_contacts.bin"
RECEIPT = HERE / "energy_contacts.json"


def pack(values):
    if len(values) % 8:
        values = np.pad(values, (0, -len(values) % 8))
    octets = values.astype("<u8").reshape(-1, 8)
    shifted = octets << (5 * np.arange(8, dtype="<u8"))
    data = shifted.sum(axis=1, dtype="<u8")
    return data.view("u1").reshape(-1, 8)[:, :5].tobytes()


def generate(directory, contacts, links, homes, output):
    ref.table.verify(directory)
    d = json.loads(directory.read_bytes())
    require(
        ref.digest(contacts) == d["contacts"]["sha256"]
        and ref.digest(homes) == ref.HOME_DIGEST,
        "material",
    )
    views = ref.entries((links, homes), True)
    output.parent.mkdir(exist_ok=True, parents=True)
    groups = {}
    with contacts.open("rb") as src, output.open("xb") as dest:
        for name, item in d["groups"].items():
            if name != "quiet" and name.partition("/")[0] not in ref.table.SETS:
                continue
            start = dest.tell()
            hist = np.zeros(25, np.int64)
            previous = -1
            for idx, page in enumerate(item["pages"]):
                codes = ref.packet(src, page)
                require(
                    previous < codes[0]
                    and dest.tell() == start + idx * ref.BLOCK * 5 // 8,
                    "page alignment",
                )
                previous = codes[-1]
                a = codes // 3
                b = views[0][codes]
                # Independent of the paired graph scan. Resolve the same home reports.
                values = 5 * ref.label(views[-1], a) + ref.label(views[-1], b)
                hist += np.bincount(values, minlength=25)
                dest.write(pack(values))
            require(hist.sum() == item["count"], "group")
            groups[name] = dict(
                byte_offset=start,
                count=item["count"],
                histogram=ref.group_hist(name, hist),
            )
            print(name, item["count"], flush=True)
    return dict(
        manifest_sha256=PIN,
        directory_sha256=ref.table.DIGEST,
        symbols=ref.CODES,
        bytes=output.stat().st_size,
        sha256=ref.digest(output),
        groups=groups,
    )


def validate(r):
    data = ref.read()
    require(
        r["manifest_sha256"] == PIN
        and r["directory_sha256"] == ref.table.DIGEST
        and r["symbols"] == ref.CODES,
        "provenance",
    )
    require(
        set(r["groups"])
        == {
            k
            for k in data["groups"]
            if k == "quiet" or k.partition("/")[0] in ref.table.SETS
        },
        "coverage",
    )
    offset = 0
    for name, group in r["groups"].items():
        expected = data["groups"][name]
        require(
            group["histogram"] == expected["histogram"]
            and group["count"] == expected["count"]
            and group["byte_offset"] == offset,
            "independent counts",
        )
        offset += 5 * ((group["count"] + 7) // 8)
    require(offset == r["bytes"], "index length")


@lru_cache(maxsize=1)
def verified(path, stamp):
    r = json.loads(RECEIPT.read_bytes())
    validate(r)
    require(
        path.stat().st_size == r["bytes"] and ref.digest(path) == r["sha256"],
        "index checksum",
    )
    return r["groups"]


def pair(name, entry, path=PATH):
    g = verified(path, path.stat().st_mtime_ns)[name]
    if not 1 <= entry <= g["count"]:
        raise ValueError("Bad entry")
    byte, shift = divmod(5 * (entry - 1), 8)
    with path.open("rb") as f:
        f.seek(g["byte_offset"] + byte)
        code = (int.from_bytes(f.read(2), "little") >> shift) & 31
    return ref.CODES[code // 5] + ref.CODES[code % 5]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("directory", "contacts", "links", "homes"):
        p.add_argument(k, type=Path)
    p.add_argument("--output", type=Path, default=PATH)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    r = generate(args.directory, args.contacts, args.links, args.homes, args.output)
    validate(r)
    if args.write:
        RECEIPT.write_text(json.dumps(r, indent=2) + "\n")
    require(json.loads(RECEIPT.read_bytes()) == r, "cache differs from receipt")
    print(r["sha256"])
