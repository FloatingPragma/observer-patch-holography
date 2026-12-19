"""The competing forecasts differ only through the recursively updated links."""

import json

import numpy as np
import pytest

from ..turnaround import forecast
from . import audit, cross, meter, read, settle
from .test_passage import _compare


def test_every_scored_sign_matches_the_sealed_panel():
    result = cross.report()
    _compare(result, json.loads((settle.HERE / "cross.json").read_bytes()))
    original = json.loads((settle.HERE / "results.json").read_bytes())
    assert result["view"] == original["view"]
    assert result["pad"] == 1e-7
    for key, signs in result["reports"].items():
        previous = {r["origin"]: r for r in original["reports"][key]}
        info, _, _ = settle.read(key)
        for row in signs:
            old = previous.pop(row["origin"])
            assert (row["sign"], row["t"], row["j"]) == (
                old["sign"],
                old["t"],
                old["j"],
            )
            assert row["p"] == pytest.approx(old["p"], abs=1e-12)
            vacancy = info["initial_loads"][row["origin"]] == 0
            assert row["direction"] == (
                "double_to_vacancy" if vacancy else "vacancy_to_double"
            )
        assert not previous
    for level, n in [("L3", 115), ("L2", 153)]:
        s = result["panels"][level]
        assert s["joint"]["n"] == n
        assert s["joint"]["max_error"] < 1e-7
        assert s["above"] == (s["joint"]["score"] > np.log(200))
        assert s["above"]
        for direction in cross.DIRECTIONS.values():
            llr = []
            for key, rows in result["reports"].items():
                if key.startswith(level):
                    for row in rows:
                        if row["direction"] == direction:
                            a, b = [
                                0.5 + row["sign"] * (row[k] - 0.5)
                                for k in ("p", "omitted")
                            ]
                            llr.append(np.log(a - 1e-7) - np.log(b + 1e-7))
            assert sum(llr) == pytest.approx(s[direction]["score"], abs=1e-11)


def test_same_source_as_independent_opening_averages():
    for key in settle.cases(settle.ROOT):
        info, tape, _ = settle.read(key)
        rows = read.select(info, tape["lab"])
        masks = cross.masks(info, tape, rows)
        _, measured = meter.design(info, tape, rows)
        # A close needs a later opening to be included in the meter comparison.
        for k, q in enumerate((-1, 1)):
            np.testing.assert_array_equal(masks[q][:-1], measured[:, :, k] != 0)


def test_mask_covers_moving_writes_including_last_but_excludes_cancellation():
    info, tape, _ = settle.read("L2-1552001")
    rows = read.select(info, tape["lab"])
    masks = cross.masks(info, tape, rows)
    assert not (masks[1] & masks[-1]).any()
    final = neutral = 0
    for row in rows:
        t, e, *_ = row["cancel"]
        assert not masks[-1][t - 1, e] and not masks[1][t - 1, e]
        final += t in row["movement"]
        neutral += row["cancel"][2] != row["j"]
    assert final and neutral
    for q, mask in masks.items():
        assert mask.sum() == sum(r["hops"] for r in rows if r["q"] == q)
    with pytest.raises(ValueError, match="duplicated"):
        cross.masks(info, tape, rows + rows[:1])


def test_same_pulses_and_later_response_on_an_unmasked_seam():
    info, tape, _ = settle.read("L2-1552001")
    rows = read.select(info, tape["lab"])
    omit = cross.masks(info, tape, rows)[1]
    targets = [r for r in rows if r["q"] == -1]
    base = forecast.transforms(info, tape, targets)
    changed = forecast.transforms(info, tape, targets, omit)
    indirect = []
    for r, a, b in zip(targets, base, changed, strict=True):
        crossings = iter(
            (t, e)
            for t, e, _, _, _, _, w, _ in r["events"]
            if (w // 27 + w // 9 % 3) % 2 and w // 27 != w // 3 % 3
        )
        for (tag, u, param), (alt, v, other) in zip(a, b, strict=True):
            assert (tag, param) == (alt, other)
            if tag != "cross":
                np.testing.assert_array_equal(u, v)
                continue
            t, e = next(crossings)
            if not omit[: t - 1, e].any():
                indirect.append(float(np.max(abs(u - v))))
        assert next(crossings, None) is None
    assert max(indirect) > 0.1
    # A kick at the close cannot alter the crossing earlier in that same write.
    short = [r for r in targets if omit[r["t"] - 1].any()]
    last = max(r["t"] for r in short)
    late = omit.copy()
    late[: last - 1] = False
    assert late[last - 1].any()
    assert cross.predict(info, tape, short, late) == cross.predict(info, tape, short)
    for reader in (forecast.transforms, audit.forecast):
        with pytest.raises(ValueError, match="omission flag"):
            reader(info, tape, targets, omit[:-1])
