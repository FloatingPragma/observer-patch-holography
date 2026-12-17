"""Use six colour readings to test an individual path against a planar control.

The rank estimate requires only the ranges, with no home axes or matched
orientation supplied. The receiver alignment is used for the joint events.
"""

import json
from itertools import combinations

import numpy as np

from . import wave_map as wm
from .echo_path import PREDICTION
from .echo_score import TEST
from .home_clock import LOCAL
from .registration import HERE, digest

RAW = HERE / "echo_steps.json"


def joint(rows, plan, labs):
    # At most one common history per bin on a known single launch.
    relabel = str.maketrans(LOCAL, plan["agreement"]["match"])
    record = {}
    for k, group in enumerate(rows):
        if sum(n for _, _, n in group) != wm.N:
            raise ValueError("Unnormalized terminal counts")
        for a, b, n in group:
            tags = []
            for t, z in zip(("A", "B"), (a, b), strict=True):
                frame = plan["receivers"][t]
                s = labs[t]["launches"][k]
                u = wm.decode(frame["levels"], z)
                if u == ".":
                    u = s + s
                if u[0] != s:
                    raise ValueError("Contradictory launch")
                tags.append(u)
            if tags[0].translate(relabel) != tags[1]:
                raise ValueError("Incompatible terminal records")
            gaps = []
            for t, tag in zip(("A", "B"), tags, strict=True):
                route = plan["receivers"][t]["paths"][tag]
                gaps.append(abs(route["probability"] - n / wm.N))
                assert gaps[-1] < (len(route["active"]) + 1) * wm.EPS
            assert tags[0] not in record
            record[tags[0]] = {
                "bins": [a, b],
                "frequency": n / wm.N,
                "max_residual": max(gaps),
            }
    return record


def metric(lengths, course):
    # Gram of the three successive moves. Squared distance errors add
    # to at most twice D2 in any entry and 6 D2 in operator norm.
    table = np.zeros((4, 4))
    for i, j in combinations(range(4), 2):
        value = lengths[wm.key(course[i], course[j])]
        table[i, j] = table[j, i] = value
    gram = (table[1:, :3] + table[:3, 1:] - table[1:, 1:] - table[:3, :3]) / 2
    eig = np.linalg.eigvalsh(gram)
    return {
        "squares": table.tolist(),
        "gram": gram.tolist(),
        "spectrum": eig.tolist(),
        "least_interval": [eig[0] - 6 * wm.D2, eig[0] + 6 * wm.D2],
    }


def make():
    raw, plan, opened = [json.loads(p.read_bytes()) for p in (RAW, PREDICTION, TEST)]
    assert raw["prediction"] == opened["prediction"] == digest(PREDICTION)
    assert (
        raw["manifest_sha256"] == plan["manifest_sha256"] == opened["manifest_sha256"]
    )
    assert raw["trials"] == wm.N
    records = joint(raw["paired"], plan, raw["surveys"])
    reports = {}
    for t, survey in raw["surveys"].items():
        frame = plan["receivers"][t]
        names = opened["opened"][t]["names"]
        trans = str.maketrans(names, LOCAL)
        lengths = {
            edge: wm.square(frame["levels"], frame["clocks"], rows)
            for edge, rows in survey["ranges"].items()
        }
        err = max(abs(v - frame["squares"][k]) for k, v in lengths.items())
        assert len(lengths) == 11 and err < wm.D2
        checks = {}
        for path in ("PVXT", "VPWZ"):
            u = path.translate(trans)
            tag = u[0] + u[-1]
            h = plan["times"][t]["predictions"]["b"]["positions"][tag]
            assert "".join(x for i, x in enumerate(h) if i == 0 or x != h[i - 1]) == u
            rec = metric(lengths, u)
            lo, hi = rec["least_interval"]
            if path == "PVXT":
                assert lo > 0.105
            else:
                assert lo < 0 < hi and rec["spectrum"][1] > 0.1
            checks[path] = {
                **rec,
                "event": tag,
                "history": h.translate(str.maketrans(LOCAL, names)),
            }
        reports[t] = {"max_error": err, "routes": checks}
    cited = {path: records[a["event"]] for path, a in reports["A"]["routes"].items()}
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "input": digest(RAW),
        "plan": digest(PREDICTION),
        "pair_count": len(records),
        "shared": cited,
        "all": records,
        "squared_radius": wm.D2,
        "operator_radius": 6 * wm.D2,
        "surveys": reports,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
