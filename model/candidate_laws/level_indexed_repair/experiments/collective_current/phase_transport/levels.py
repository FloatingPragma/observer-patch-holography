"""Audit what transfers across levels, with and without receipt order."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path


moving = run_path(str(Path(__file__).resolve().with_name("moving.py")))
run = moving["run"]
read = moving["read"]


def check_region():
    """Check all levels explicitly without allocating or evolving full spheres."""
    grid = run["lab"]["discs"]["region"]["grid"]
    near = run["lab"]["discs"]["near"]
    chart = run["lab"]["chart"](202, 0)[0]
    assert chart.radius == 25
    checked = 0
    for level in range(8, 203):
        assert not grid["protected"](level).intersection(chart.distance)
        for h, d in chart.distance.items():
            if d >= chart.radius:
                continue
            for k, v in enumerate(near(h)):
                assert grid["peer"](grid["cfg"], level, h, k) == (v, near(v).index(h))
                checked += 1
    return checked


def normalize(word):
    for receipt, group in groupby(word, lambda k: k >= 3):
        yield from sorted(group) if receipt else group


def comparison():
    raw = gzip.decompress(run["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == moving["DIGEST"]
    by_design = {}
    for (design, _, _, records), promised in zip(json.loads(raw), run["trials"](), strict=True):
        assert tuple(design) == promised
        level, rot, desc, _ = design
        panel = run["probe"]["rim"](level, rot, run["limits"](level)[0])
        _, _, offset = run["lab"]["chart"](level, rot)
        by_design[promised] = {
            x: tuple(read["decode"](u // 2, offset[u // 2], desc, w))
            for (x, u), w in zip(panel.items(), records, strict=True)
        }

    counts = Counter()
    for (level, rot, desc, setting), panel in by_design.items():
        if level != 5:
            continue
        for x, word in panel.items():
            later = by_design[202, rot, desc, setting][x]
            counts["ordered" if word == later[:len(word)] else "reordered"] += 1
            assert tuple(normalize(word)) == tuple(normalize(later[:len(word)]))
            groups = tuple(read["groups"](word))
            assert groups
            for order in (desc, not desc):
                target = by_design[202, rot, order, setting][x]
                assert groups == tuple(read["groups"](target))[:len(groups)]
            if setting % 4 in (0, 3):
                other = by_design[202, rot, desc, setting ^ 3][x]
                counts["control"] += 1
                counts["different"] += groups != tuple(read["groups"](other))[:len(groups)]
    return counts


if __name__ == "__main__":
    print(check_region(), comparison())
