"""Reproduce the published tables using only the two holders, receiver and counts."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

from . import (
    face_trial,
    flight,
    rim_field,
    rim_free_read,
    rim_read,
    rim_release,
    rim_score,
    rim_thin,
    rim_time,
    rim_trial,
)

PAGES = Path(__file__).with_name("rim_pages.json.gz")


def check(reports, free):
    for panel in [*reports.values(), free]:
        digest = panel["manifest"]
        if len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest):
            raise ValueError("Invalid manifest hash")
        for _, pair, receiver, counts in panel["records"]:
            if not all(type(v) is int and 0 <= v < 20 for v in [*pair, receiver]):
                raise ValueError("Invalid home")
            assert len(counts) == 2 and all(type(n) is int and n >= 0 for n in counts)
            assert sum(counts) < 150000
    for (name, pair, _, _), (law, expected, _) in zip(
        free["records"], rim_release.designs(), strict=True
    ):
        if name != law or pair != sorted(expected):
            raise ValueError("Unbooked launch mismatch")
    for k in ("ring", "face", "deeper"):
        if k in rim_read.OUTER:
            assert reports[k]["manifest"] == rim_read.OUTER[k]
            design = [(name, 1) for name, _, _ in face_trial.designs(k)]
        else:
            design = [(name, s) for name, _, s, _ in rim_trial.designs()]
        for (name, pair, h, counts), (law, s) in zip(
            reports[k]["records"], design, strict=True
        ):
            i, j = pair
            assert name == law and i < j
            assert rim_field.distances()[i, j] == s


def projection(base):
    data = rim_score.records(base, False)
    free = json.loads((base / "free_clocks.json").read_bytes())
    check(data, free)
    assert (
        free["manifest"]
        == sha256((base / "free" / "manifest.json").read_bytes()).hexdigest()
    )
    # A JSON array retains the predeclared panel order across encoders.
    raw = flight.encode([*data.values(), free])
    return raw


def unpack(raw):
    ring, face, deeper, free = json.loads(raw)
    reports = dict(ring=ring, face=face, deeper=deeper)
    check(reports, free)
    return reports, free


def prepare(folder, raw):
    """Keep the original outer panels for a fresh test on deeper launches."""
    data, _ = unpack(raw)
    folder.mkdir()
    (folder / "outer.json").write_bytes(
        flight.encode({k: data[k] for k in rim_read.OUTER})
    )
    for name in ("PLAN.md", "FREE.md"):
        (folder / name).write_bytes(PAGES.with_name("RIM.md").read_bytes())


def compare(raw, fresh):
    """Compare every address and count, allowing the two new plan hashes to change."""
    data, free = unpack(raw)
    repeat, native = unpack(fresh)
    for key in data:
        if data[key]["records"] != repeat[key]["records"]:
            raise ValueError(f"Different {key} records")
    if free["records"] != native["records"]:
        raise ValueError("Different free records")


def reproduce(raw):
    reports, free = unpack(raw)
    rows = reports["deeper"]["records"]
    forecast = rim_thin.predict(rim_thin.groups(rows, False))
    return dict(
        projection=sha256(raw).hexdigest(),
        free=rim_free_read.score(free["records"]),
        angles=rim_score.score(rim_score.samples(reports)),
        clocks=rim_time.score(reports),
        transfer=rim_thin.evaluate(rim_thin.groups(rows, True), forecast),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    p = argparse.ArgumentParser(description=__doc__)
    action = p.add_mutually_exclusive_group()
    action.add_argument("--prepare", type=Path)
    action.add_argument("--compare", type=Path)
    args = p.parse_args()
    pages = gzip.decompress(PAGES.read_bytes())
    if args.prepare:
        prepare(args.prepare, pages)
    elif args.compare:
        fresh = projection(args.compare)
        compare(pages, fresh)
        print("All four panels agree. New SHA-256", sha256(fresh).hexdigest())
    else:
        print(json.dumps(reproduce(pages), indent=2, allow_nan=False))
