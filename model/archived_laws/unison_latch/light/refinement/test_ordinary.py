"""Check the archived scores and recompute short windows without hidden inputs."""

import json

import numpy as np
import pytest

from . import ordinary as one


def saved():
    return json.loads(one.OUTPUT.read_text())["campaigns"]


def test_stored_scores_retain_the_late_numerical_misses():
    count = 0
    for phase, group in saved().items():
        assert group["receipt"] == one.packet.digest(one.acquire.paths(phase)[0])
        assert (
            len(group["shifted_sign_or_length_changes"])
            == {
                "point": 0,
                "aperture": 25,
                "fine": 1,
            }[phase]
        )
        for row in group["histories"]:
            values = {k: np.array(v) for k, v in row["readings"].items()}
            actual = values.pop("recorded")
            count += len(actual)
            for k, v in values.items():
                assert one.scores(v, actual) == row["scores"][k]
            np.testing.assert_array_equal(values["graph"], values["past"])
            if row["level"] == 1:
                np.testing.assert_array_equal(values["graph"], values["aperture"])
            assert row["scores"]["inner"]["hits"] == 0
            if row["opening"] == 202612903:
                assert row["scores"]["past"]["first_miss"] == 47
                assert row["scores"]["past"]["hits"] == 48
                assert row["scores"]["matched_arithmetic"]["hits"] == 125
            else:
                assert row["scores"]["graph"]["hits"] == len(actual)
    assert count == 328


@pytest.mark.parametrize("phase", ["point", "fine"])
def test_target_mask_without_future_gains_or_omitted_offers(phase):
    (seed, src, sign), _, (info, tape, _) = next(one.acquire.load(phase))
    row = saved()[phase]["histories"][0]
    assert (seed, src, sign) == (row["opening"], -1, 0)
    data = one.inputs(info, tape["lo"], tape["hi"], tape["lab"])
    maps = one.chart.maps(info)
    np.testing.assert_array_equal(
        tape["close"][:, data.target], row["readings"]["recorded"]
    )
    for name, key in (("graph", "graph"), ("seam", "aperture")):
        bins = maps[name][:, data.target]
        # Check both an early mask and reuse beyond the common prefix.
        last = int(bins.max()) + 1
        window = data._replace(gains=data.gains[:last], local=data.local[:last])
        cached = one.series(window, bins)
        np.testing.assert_allclose(
            cached, row["readings"][key][:last], atol=1e-10, rtol=0
        )
        for w in (2, last):
            opening = data.opening.copy()
            opening[:, bins > w] = np.nan
            gains = data.gains.astype(float)
            gains[np.arange(1, len(gains) + 1)[:, None] + bins[None, :] > w] = np.nan
            local = np.full_like(data.local, np.nan)
            local[w - 1] = data.local[w - 1]
            hidden = data._replace(opening=opening, gains=gains, local=local)
            assert one.predict(hidden, bins, w) == pytest.approx(
                cached[w - 1], abs=1e-11, rel=0
            )


def test_six_late_sources_in_each_unshifted_fine_delivery():
    rows = iter(saved()["fine"]["histories"])
    for (seed, _, sign), _, (info, tape, _) in one.acquire.load("fine"):
        if sign:
            continue
        row = next(rows)
        assert seed == row["opening"]
        values = row["readings"]
        late = row["delayed_sources"]
        assert late == [66, 72, 244, 246, 247, 249]
        assert row["extra_sources"] == 85
        info2 = row["diagnostic"]
        assert info2["smallest_miss"] > 2.5e-5
        # Decode each gain from the opposite home, independently of front._gains.
        data = one.inputs(info, tape["lo"], tape["hi"], tape["lab"])
        words = one.sphere._codes(info).reshape(data.mesh.n, -1, 3).astype(int)
        active = set()
        for edge in late:
            left, right = data.mesh.pair[edge]
            visit = np.nonzero(tape["lab"][:, right] == left)[1]
            codes = words[right, np.arange(len(visit)), visit]
            gain = codes // 3 % 3 - codes // 27
            np.testing.assert_array_equal(-gain, data.gains[:, edge])
            active.update((np.flatnonzero(gain[:-2]) + 3).tolist())
        observed = tape["close"][:, 60]
        bad = np.flatnonzero(abs(values["aperture"] - observed) > one.TOL) + 1
        assert bad.tolist() == [2, *sorted(active)] == info2["aperture_misses"]
        assert sorted(active) == info2["writes_missing_nonzero_gain"]
        # Re-admitting the missing first offers is enough on write two.
        aperture = one.chart.maps(info)["seam"][:, 60].copy()
        aperture[late] = 2
        assert abs(one.predict(data, aperture, 2) - observed[1]) < 1e-11
        assert abs(info2["errors_on_write_two_omitting_one_source"]["66"]) > 0.004
