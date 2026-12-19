"""Independent contact selection and checks on the original deliveries."""

import json
from collections import Counter

import numpy as np
import pytest
from scipy.stats import ncx2

from model.candidate_laws.unison_thread.entropy import read


def scalar(info, tape):
    """Follow only the upper endpoint, then enumerate local completions."""
    faces = info["faces"]
    edges = sorted({tuple(sorted((f[k], f[k - 1]))) for f in faces for k in range(3)})
    index = {pair: i for i, pair in enumerate(edges)}
    raw = read.sphere._codes(info)
    records = []
    for t, lab in enumerate(tape["lab"][:-1]):
        if t == 0:
            continue
        for b, k in zip(*np.where(lab < np.arange(len(faces))[:, None])):
            word = int(raw[b, 3 * t + k])
            total = word // 27 + word // 9 % 3
            if total % 2 == 0:
                continue
            a = lab[b, k]
            e = index[tuple(sorted(set(faces[a]) & set(faces[b])))]
            s = word % 3 - word // 3 % 3
            tails = {
                int(i): list(lab[i, list(lab[i]).index(j) + 1 :])
                for i, j in [(a, b), (b, a)]
            }
            todo = [(i, j) for i, tail in tails.items() for j in tail]
            if len(todo) > 1:
                continue
            r = 0
            if todo:
                i, j = todo[0]
                if lab[j, -1] != i:
                    continue
                z = int(raw[j, 3 * t + 2]) // 27
                options = Counter()
                for win in (a, b):
                    load = total // 2 + int(i == win)
                    for end in ((load + z) // 2, (load + z + 1) // 2):
                        options[win, load, end] += 1
                if sorted(options.values()) != [1, 1, 2]:
                    continue
                quiet = options.most_common(1)[0][0]
                if quiet[1] != z:
                    continue
                assert all(
                    any(w == win and x == y for w, x, y in options) for win in (a, b)
                )
                r = 1 if quiet[0] == b else -1
            records.append((t + 1, e, total, s, r))
    return np.array(sorted(records))


@pytest.mark.parametrize("key", ["1503001", "1513001"])
def test_actual_selection(key):
    if key == "1503001":
        info, tape = read.run.receive("L3-1503001", 1279, read.run.HERE / "phase")[:2]
    else:
        info, tape = read.window.read()[:2]
    rows, _, _ = read.transactions(info, tape)
    np.testing.assert_array_equal(rows, scalar(info, tape))
    assert len(rows) == len(set(map(tuple, rows[:, :2])))
    result = read.measure(info, tape)
    stored = json.loads((read.HERE / "results.json").read_bytes())["cases"][key]
    assert result["rows_sha256"] == stored["rows_sha256"]
    assert not result["calibration"]["reject"]
    assert result["omission"]["reject"]
    for name in ("calibration", "omission", "last", "child", "offsets"):
        row = result[name]
        assert row["df"] == stored[name]["df"]
        assert row["statistic"] == pytest.approx(stored[name]["statistic"])
        if "rms_cost_lower" in row:
            assert row["reject"]
            count = len(rows) if name == "offsets" else int((rows[:, 4] == 0).sum())
            if name == "child":
                count = len(rows) - count
            nc = 12 * count * stored[name]["rms_cost_lower"] ** 2
            assert ncx2.sf(row["statistic"], row["df"], nc) == pytest.approx(read.ALPHA)


def test_group_offsets_and_fitted_price():
    info, tape = read.window.read()[:2]
    rows, _, _ = read.transactions(info, tape)
    rows = rows[rows[:, 1] < 128]
    t, e, k, sign, r = rows.T
    meter = (tape["lo"][1:] + tape["hi"][1:]) / 2
    result = read.slopes(rows, meter)
    names, group = np.unique(rows[:, 1:3], axis=0, return_inverse=True)
    design = np.column_stack((np.eye(len(names))[group], r))
    x = meter[t - 1, e] - sign / 2
    fitted, _, rank, _ = np.linalg.lstsq(design, x, rcond=None)
    assert result["offsets"]["df"] == len(rows) - rank
    expected = np.linalg.norm(design @ fitted - x) ** 2 / 3
    assert result["offsets"]["statistic"] == pytest.approx(expected)
    assert read.slopes(rows[:1], meter)["offsets"]["df"] == 0


def test_common_opening_shift_keeps_the_context():
    info, tape = read.window.read()[:2]
    first = read.measure(info, tape)
    rows, _, _ = read.transactions(info, tape)
    label, edge, _, _, _ = rows[rows[:, 4] == 0][0]
    for key in ("lo", "hi"):
        tape[key][label, edge] += 10
    after = read.measure(info, tape)
    assert after["rows_sha256"] == first["rows_sha256"]
    assert after["last"]["statistic"] != first["last"]["statistic"]
    assert after["child"] == first["child"]
