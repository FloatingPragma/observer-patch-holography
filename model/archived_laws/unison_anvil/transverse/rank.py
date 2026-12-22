"""Additional test of a two-component linear response along a repeated route."""

from collections import Counter, defaultdict
from pathlib import Path
import sys
import json
from itertools import combinations

from ...unison_counterflow.node import obs
from ...unison_return_field.replay import delivered
from ..corner.release import settings
from . import read, law, scale
from .release import BOOK


def determinant(a, b, c):
    x, y, z = a
    u, v, w = b
    p, q, r = c
    return x * (v * r - w * q) - y * (u * r - w * p) + z * (u * q - v * p)


def panel(info, tape, name, arm):
    rows, m, *_ = read.prepare(info, tape, name)
    tracks = scale.trace(
        info["neighbors"],
        info["partners"],
        rows[:, :, 3:6],
        m[:, :, :, 4],
        m[:, :, :, 5],
        m[:, :, :, 9],
    )
    counts = Counter()
    groups = defaultdict(dict)
    for token, path in tracks.items():
        for start in range(len(path) - 2):
            window = path[start : start + 3]
            if not all(r[-1] for r in window):
                continue
            homes = (window[0][1], *(r[2] for r in window))
            if len(set(homes)) != 4:
                continue
            first, middle, last = window
            same = (middle[3] - first[4]) % 3 == (last[3] - middle[4]) % 3
            # Keep each source once on this route. Group only by the
            # actual four homes in this one release.
            reading = [
                (int(rows[t, c, 0]), int(m[t, c, y, 7]), int(m[t, c, y, 8]))
                for t, b, c, x, y, flag in window
            ]
            groups[homes, same].setdefault(token, reading)
    examples = []
    mixed = []
    for (homes, same), by_source in groups.items():
        kind = "same" if same else "other"
        counts[kind + "_paths"] += 1
        reports = []
        for token, row in by_source.items():
            if not same:
                mixed.append(
                    dict(
                        source=scale.address(rows, *token[:2]), homes=homes, records=row
                    )
                )
            a, b, c = (obs(h / read.U) for _, h, _ in row)
            reports.append((token, row, (a, b, c)))
            w = obs(row[0][2] / read.U)
            check = (a + c if same else a * a + b * b + c * c - w * (2 + w)).admits(0)
            counts[kind + ("_fit" if check else "_fail")] += 1
        if len(reports) < 3:
            continue
        counts[kind + "_repeated"] += 1
        witness = None
        for items in combinations(reports, 3):
            det = determinant(*(r[2] for r in items))
            if not det.admits(0):
                witness = dict(
                    homes=homes,
                    source=[scale.address(rows, *r[0][:2]) for r in items],
                    records=[r[1] for r in items],
                    det=det.values(),
                )
                break
        if witness:
            counts[kind + "_rank3"] += 1
            examples.append(witness)
    return dict(counts=dict(counts), examples=examples, mixed=mixed), {}


def survey(root, book, *, training=False):
    results = {}
    for level, seed in book:
        sources = (
            [("cross", law)] if training else [("cross", law), ("axial", law.corner)]
        )
        for folder, src in sources:
            for name, key, item, res, _ in delivered(
                root / f"{folder}-{seed}", src.LAW, settings(level, seed), panel
            ):
                if training and (name, item["arm"]) != ("spindle", "blind"):
                    continue
                tag = "/".join((folder, name, key))
                results[tag] = res
                print(tag, res["counts"], flush=True)
    return results


if __name__ == "__main__":
    result = dict(
        pilot=survey(Path(sys.argv[1]), law.PILOT, training=True),
        test=survey(Path(sys.argv[1]), BOOK),
    )
    Path(sys.argv[2]).write_text(
        json.dumps(result, allow_nan=False) + "\n", encoding="utf-8"
    )
