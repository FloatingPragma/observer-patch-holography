"""Read simple return paths, without preparing a change or choosing a stop."""

from pathlib import Path
from itertools import combinations
from functools import lru_cache
import json
import sys

import numpy as np

from ..causal_clock import records as rec, flight
from ..seal_survey import larger
from ..optical_response import impulse, sky

HERE = Path(__file__).parent


def loops(stories):
    for story in stories:
        for start, move in enumerate(story):
            seen = {move[2]}
            for j in range(start, len(story)):
                home = story[j][3]
                if home in seen:
                    if home == move[2] and j >= start + 2:
                        yield story[start : j + 1]
                    break
                seen.add(home)


def inspect(info, profile):
    mesh = rec.reader.layout(info)
    words = rec.words(info, mesh)
    stories = rec.trace(mesh, words)
    faces = np.asarray(info["faces"])
    xyz = sky.round_chart(faces).xyz

    @lru_cache(None)
    def gap(i, j):
        return flight.separation(xyz[faces[i]], xyz[faces[j]])

    count = 0
    found = []
    for moves in loops(stories):
        count += 1
        duration = moves[-1][0] - moves[0][0] + 1
        a = moves[0][2]
        for j, k in combinations(range(1, len(moves)), 2):
            b, c = moves[j][2], moves[k][2]
            d = [gap(a, b), gap(b, c), gap(c, a)]
            if min(d) <= 0:
                continue
            ratio = sum(d) * profile / duration
            found.append(
                dict(
                    moves=moves,
                    stops=[0, j, k],
                    homes=[a, b, c],
                    budget=duration,
                    gaps=d,
                    ratio=ratio,
                )
            )
    best = sorted(found, key=lambda row: -row["ratio"])
    return dict(
        cycles=count,
        choices=len(found),
        fast=sum(bool(t["ratio"] > 1) for t in best),
        best=best[:5],
    )


def run(root):
    out = {}
    profile = json.loads((impulse.HERE / "radar.json").read_bytes())
    for key in larger.KEYS:
        info, _, _, receipts = larger.read(root, "spindle", key)
        floor = profile["L"] * profile["cases"][key]["m"]
        row = inspect(info, floor)
        out[key] = dict(receipts=receipts, floor=floor, **row)
        print(
            key, row["cycles"], row["choices"], row["fast"], row["best"][:1], flush=True
        )
    return out


if __name__ == "__main__":
    (HERE / "routes.json").write_text(
        json.dumps(run(Path(sys.argv[1])), indent=1, allow_nan=False) + "\n"
    )
