"""Independent recount using receiver words and opening contrasts."""

from hashlib import sha256
import json

import numpy as np

from ...chime import sphere
from ...unison_loom import reader
from .. import records
from . import read

REPORT = json.loads((read.HERE / "scores.json").read_bytes())
PIN = "d98f9f641a3edb31a84e1ee5315ad653f20b54c4e540db47fe5765bb235d4af5"


def test_totals():
    assert sha256((records.ROOT / "manifest.json").read_bytes()).hexdigest() == PIN
    for law, results in REPORT["pooled"].items():
        for sign, group in results.items():
            rows = [r[sign] for k, r in REPORT["quiet"].items() if k.startswith(law)]
            assert len(rows) == 8
            for field in (
                "starts",
                "single",
                "moves",
                "earlier",
                "opened",
                "log_equal",
                "prefix",
            ):
                if field in group:
                    np.testing.assert_allclose(
                        group[field], np.sum([r[field] for r in rows], axis=0)
                    )
            np.testing.assert_allclose(
                group["z"], group["opened"] / np.sqrt(group["moves"] * 4.5)
            )
    for k, v in read.combine(list(REPORT["reversed"].values())).items():
        np.testing.assert_allclose(v, REPORT["pulse"][k])


def recount(info, tape, adaptive):
    """Find isolated stars by walking the graph. Count from the partner's word."""
    layout = reader.layout(info)
    edges = {tuple(p): e for e, p in enumerate(layout.pair)}
    near = info["neighbors"]
    balls = [
        (set(row).union(*(near[j] for j in row)) - {i}) for i, row in enumerate(near)
    ]
    code = sphere._codes(info).reshape(layout.n, -1, 3).astype(int)
    labels = tape["lab"].tolist()
    table = np.zeros((4, 4), int)
    starts = eligible = exits = 0
    opened = earlier = 0.0
    for t in range(1, info["passes"]):
        load = code[:, t, 0] // 27
        occupied = set(np.flatnonzero(load != 1))
        for i in occupied:
            if balls[i] & occupied:
                continue
            starts += 1
            q = load[i] - 1
            previous, fresh, choices = [], [], []
            for j in labels[t][i]:
                e = edges[min(i, j), max(i, j)]
                s = q if i < j else -q
                lo, hi = tape["lo"][t, e], tape["hi"][t, e]
                previous.append(s * tape["close"][t - 1, e])
                fresh.append(s * (lo + hi) / 2)
                choices.append(s * (lo - hi) < 0)
            j = labels[t][i][0]
            mirror = code[j, t, labels[t][j].index(i)]
            if mirror // 27 == 1:
                eligible += 1
                assert (mirror // 3 % 3 == load[i]) == choices[0]
                if choices[0]:
                    exits += 1
                    opened += fresh[0] - (fresh[1] + fresh[2]) / 2
                    earlier += previous[0] - (previous[1] + previous[2]) / 2
            if adaptive:
                assert previous == sorted(previous, reverse=True)
                k = sum(v > 0.5 for v in previous)
                rank = next((r for r, v in enumerate(choices[:k], 1) if v), 0)
                table[k, rank] += 1
    return starts, eligible, exits, opened, earlier, table


def audit(names):
    for name in names:
        panel = {}
        for law in ("shuttle", "spindle"):
            for setting in ("quiet", "plus", "minus"):
                key = f"{law}/{name}/{setting}"
                info, tape, _, seals = records.receive(records.ROOT, key, MANIFEST[key])
                assert seals == RECEIPTS[key]
                adaptive = law == "shuttle"
                star = read.isolated(info, tape, adaptive)
                if setting != "quiet":
                    panel[law, setting] = read.second(info, tape, star)
                    continue
                row = REPORT["quiet"][key]
                for sign, scores in read.summary(star, adaptive).items():
                    for k, v in scores.items():
                        np.testing.assert_allclose(v, row[sign][k])
                sample = recount(info, tape, adaptive)
                fields = ("starts", "single", "moves", "opened", "earlier")
                np.testing.assert_allclose(sample[:-1], [row["all"][k] for k in fields])
                if adaptive:
                    np.testing.assert_array_equal(sample[-1], row["all"]["prefix"])
        pulse = read.reversal(panel)
        assert pulse == REPORT["reversed"][name]
        # Independently reconstruct signed exits from the measured pulse
        # difference and fair signs. Skip starts without two positive choices.
        a, b = [panel["shuttle", s] for s in ("plus", "minus")]
        weight = np.rint((a["first"] - b["first"]) / 4)
        eligible = [(x["first"][x["slot"]] * x["side"] > 0.5) for x in (a, b)]
        switched = eligible[0] & eligible[1] & (a["slot"] != b["slot"])
        attempts = moves = 0
        for x in (a, b):
            j = x["slot"][switched]
            hit = (x["side"][switched] > 0) != x["ordering"][j]
            attempts += int(np.count_nonzero(weight[j]))
            moves += int(np.count_nonzero(weight[j[hit]]))
        assert attempts == pulse["positive"] + pulse["negative"]
        assert moves == pulse["shuttle"]


MANIFEST = json.loads((records.ROOT / "manifest.json").read_bytes())["cases"]
RECEIPTS = json.loads((records.ROOT / "receipts.json").read_bytes())


def test_first_six_deliveries():
    audit(["L2-114093"])


if __name__ == "__main__":
    test_totals()
    audit(REPORT["reversed"])
