"""Read releases and trace third discrepancies by following local slots only."""

import json
from pathlib import Path

import numpy as np

from ...unison_loom import balance
from .. import records

HERE = Path(__file__).parent


class Arm:
    def __init__(self, info, tape):
        d, _ = balance.design(info)
        self.low, self.high = d.argmax(0), d.argmin(0)
        self.tape = tape
        self.slots = tape["lab"]
        self.codes = (
            records.sphere._codes(info)
            .reshape(len(d), -1, 3)
            .transpose(1, 0, 2)
            .astype(int)
        )
        self.start = self.codes[:, :, 0] // 27
        self.end = self.codes[:, :, -1] // 3 % 3
        j = (self.slots[:, self.high] == self.low[:, None]).argmax(2)
        x = self.codes[np.arange(len(j))[:, None], self.high, j]
        self.old_high = x // 27
        self.old_low = x // 9 % 3
        self.gain = self.old_high - x // 3 % 3

    def check_source(self, pilot, r, path, sham=False):
        ring = r["ring"]
        t = r["write"] - 1
        swaps = path["swaps"].copy()
        if sham:
            e = path["control"]
            assert (self.old_high[t, e] + self.old_low[t, e]) % 2 == 0
            swaps.append(e)
        for x, y in (("lo", "hi"), ("hi", "lo")):
            desired = pilot.tape[x][: t + 1].copy()
            desired[t, swaps] = pilot.tape[y][t, swaps]
            np.testing.assert_array_equal(self.tape[x][: t + 1], desired)
        np.testing.assert_array_equal(self.codes[:t], pilot.codes[:t])
        np.testing.assert_array_equal(self.slots[: t + 1], pilot.slots[: t + 1])
        arc = path["path"]
        assert self.start[t, arc[0]] == 2 and self.start[t, arc[-1]] == 0
        assert np.count_nonzero(self.start[t, ring] != 1) == 2
        assert np.all(self.end[t, ring] == 1)
        left, right = np.isin(self.low, ring), np.isin(self.high, ring)
        assert (self.old_low[t, right & ~left] == 1).all()
        assert (self.old_high[t, left & ~right] == 1).all()
        assert not np.any(pilot.gain[t, left ^ right])
        inside = left & right
        assert (
            np.count_nonzero(abs(self.old_low[t] - self.old_high[t])[inside] == 2) == 1
        )
        expected = pilot.gain[t].copy()
        expected[inside] = 0
        lookup = {tuple(pair): e for e, pair in enumerate(zip(self.low, self.high))}
        for i, j in zip(arc, arc[1:]):
            expected[lookup[min(i, j), max(i, j)]] = 1 if i > j else -1
        np.testing.assert_array_equal(self.gain[t], expected)

    def trace(self, start, stop, i, ring):
        """Reject a path at the first collision or ring appointment, including holds."""
        history = []
        s = 0
        q = self.start[start, i]
        for t in range(start, stop + 1):
            while s < 3:
                j = int(self.slots[t, i, s])
                word = self.codes[t, i, s]
                assert word // 27 == q != 1
                if i in ring or j in ring or word // 9 % 3 != 1:
                    return None
                moved = word // 3 % 3 == 1
                history.append((t + 1, i, j, j if moved else i))
                if moved:
                    # Continue at the next appointment of the receiving home.
                    s = self.slots[t, j].tolist().index(i)
                    i = j
                s += 1
            s = 0
        return history


def test_sources_and_tracks():
    settings = json.loads((HERE / "settings.json").read_bytes())
    result = json.loads((HERE / "result.json").read_bytes())["cases"]
    pilot = json.loads((records.ROOT / "manifest.json").read_bytes())["cases"]
    rows = {}
    for key, info, tape in records.cases(HERE / "sample"):
        _, name, arm = key.split("/")
        rows.setdefault(name, {})[arm] = Arm(info, tape)
    assert len(rows) == len(result) == 8
    counts = []
    for name, panel in rows.items():
        a, b, c = (panel[k] for k in ("a", "b", "sham"))
        r = settings[name]
        key = f"shuttle/{name}/quiet"
        quiet = Arm(*records.receive(records.ROOT, key, pilot[key])[:2])
        a.check_source(quiet, r, r["paths"][0])
        b.check_source(quiet, r, r["paths"][1])
        c.check_source(quiet, r, r["paths"][0], sham=True)
        np.testing.assert_array_equal(a.codes, c.codes)
        for k in ("close", "rate", "lab"):
            np.testing.assert_array_equal(a.tape[k], c.tape[k])
        w = r["write"]
        T = min(len(a.codes), len(b.codes))
        split = w + int(np.flatnonzero((a.gain[w:T] != b.gain[w:T]).any(1))[0])
        assert (
            split + 1
            == result[name]["first_gain"]
            == result[name]["first_different_home"]
        )
        np.testing.assert_array_equal(a.end[:split], b.end[:split])
        assert np.any(a.end[split] != b.end[split])
        row = []
        for start in (split, w, 0):
            witnesses = {}
            np.testing.assert_array_equal(a.start[start], b.start[start])
            for i in np.flatnonzero(a.start[start] != 1):
                x, y = (h.trace(start, split, int(i), r["ring"]) for h in (a, b))
                if x and y and x[-1][-1] != y[-1][-1]:
                    witnesses[i] = (x, y)
            row.append(len(witnesses))
        counts.append(row)
        if name == "L2-117093":
            assert a.start[0, 60] == 2
            x, y = witnesses[60]
            assert len(x) == len(y) == 40 and x[:-1] == y[:-1]
            assert x[-2] == (14, 53, 55, 53)
            assert x[-1] == (14, 53, 134, 134) and y[-1] == (14, 53, 61, 61)
    np.testing.assert_array_equal(np.sum(counts, axis=0), [7, 5, 2])
    np.testing.assert_array_equal(np.count_nonzero(counts, axis=0), [6, 4, 2])
