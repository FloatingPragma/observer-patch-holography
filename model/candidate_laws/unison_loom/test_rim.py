"""Check the two coarsened gate readers against the paired deliveries."""
import json
from math import erf, sqrt

import numpy as np
import pytest

from ..chime import sphere
from ..unison_dwell.read import receive
from ..unison_weave.continuity import endpoints
from . import aperture, rim, ruler
from .law import BOOKINGS, HERE


@pytest.fixture(scope="module")
def samples():
    keys = [f"L{l}-{s}" for l, s in BOOKINGS]
    return {m: {key: m.sample(key) for key in keys} for m in (rim, aperture)}


def test_matching_incidence_and_eligible_openings(samples):
    for key, trial in samples[aperture].items():
        info, tape, _, _ = receive(HERE/"records"/key)
        rows = aperture.schedule(info)
        slots, _ = endpoints(info)
        faces = np.asarray(info["faces"])
        hexes = np.flatnonzero(np.bincount(faces.ravel()) == 6)
        np.testing.assert_array_equal(sorted(rows[:, 0]), hexes)
        assert np.unique(rows[:, 4:]).size == 3*len(hexes)
        for f, a, b, j, ab, first, second in rows:
            assert f in faces[a] and f not in faces[b]
            assert info["partners"][a][j] == b and slots[a, j] == ab
            ids, count = np.unique(slots[(faces == f).any(axis=1)], return_counts=True)
            assert {first, second} <= set(ids[count == 2])
            assert ab in ids[count == 1]
            # A remote vacancy can coexist with a double at B, with all six
            # ring homes initially neutral and arbitrary ring settings.
            remote = set(np.flatnonzero((faces != f).all(axis=1)))
            assert remote - {b} - set(info["partners"][b])
        setting = ruler.settings(info, tape["lo"][0], tape["hi"][0])
        path = dict(zip(setting["faces"], setting["path"], strict=True))
        radial = 1-np.sum(setting["x"]*setting["n"], axis=1)**2
        by_face = dict(zip(setting["faces"], radial, strict=True))
        for row in trial["events"]:
            if row[0] == 1:
                assert row[8] == pytest.approx(by_face[row[5]], abs=1e-13)
        if key.startswith("L2-"):
            assert len({path[row[5]] for row in trial["events"] if row[0] == 1}) == 12


def test_four_home_cuts_disjoint_within_write(samples):
    for key, trial in samples[rim].items():
        info, _, _, _ = receive(HERE/"records"/key)
        used, corners = set(), set()
        for write, c, a, b, d, corner, *_ in trial["events"]:
            assert (write, corner) not in corners
            corners.add((write, corner))
            assert corner in info["faces"][a] and corner not in info["faces"][b]
            for home in (c, a, b, d):
                assert (write, home) not in used
                used.add((write, home))


def test_aperture_enrolment_before_own_comparison(samples):
    for key, trial in samples[aperture].items():
        info, tape, _, _ = receive(HERE/"records"/key)
        n = len(info["faces"])
        words = sphere._codes(info).reshape(n, -1, 3).astype(int)
        after = (words//3 % 3).reshape(n, -1)
        prefix = np.column_stack([info["initial_loads"], after[:, :-1]])
        events = {(row[0], row[5]): row for row in trial["events"]}
        assert len(events) == len(trial["events"])
        # Neither endpoint's current comparison supplies its own incoming load.
        for f, a, b, j, ab, ac, bd in aperture.schedule(info):
            k = info["partners"][b].index(a)
            for t in range(min(24, info["passes"])):
                d = prefix[a, 3*t+j]+prefix[b, 3*t+k]-2
                if abs(d) != 1:
                    assert (t+1, f) not in events
                    continue
                row = events.pop((t+1, f))
                np.testing.assert_array_equal(row[1:5], [ac, a, b, bd])
                one = tape["lo" if a < b else "hi"][t, ab]
                prev = tape["close"][t-1, ab] if t else 0
                # One-sided noise has variance 6, plus 3 for a previous close.
                # Its correlation with the signed standard contrast is 1/sqrt(2 or 3).
                var = 9 if t else 6
                rho = sqrt(3/var)
                x = d*(one-prev)/sqrt(var)*rho/sqrt(1-rho*rho)
                assert row[6] == pytest.approx(x, abs=2e-14)
                assert row[7] == (after[b, 3*t+k] == 1)
        assert not events


@pytest.mark.parametrize("module", [rim, aperture])
def test_withheld_detector_partner_and_auxiliary_noise(samples, module, monkeypatch):
    key = "L1-8092"
    info, tape, signs, receipts = receive(HERE/"records"/key)
    slots, _ = endpoints(info)
    base = np.asarray(samples[module][key]["events"])
    monkeypatch.setattr(module, "receive", lambda _: (info, tape, -signs, receipts))

    def read():
        return np.asarray(module.sample(key)["events"])

    # Changing the withheld endpoint at opening can affect other rings and
    # future visits. This corner's own six contrasts exclude that seam.
    i = np.flatnonzero(base[:, 0] == 1)[0]
    a, b = base[i, 2:4].astype(int)
    ab = slots[a, info["partners"][a].index(b)]
    other = tape["hi" if a < b else "lo"]
    other[0, ab] += other[0, ab]-tape["lo" if a < b else "hi"][0, ab]
    np.testing.assert_allclose(read()[i], base[i], atol=1e-13, rtol=0)

    # Later A-side shifts preserving the split may change q. Using AB's
    # residual to make the flag uniform would leak this same shift.
    i = np.flatnonzero(base[:, 0] > 1)[0]
    write, first, a, b = base[i, :4].astype(int)
    t = write-1
    ab = slots[a, info["partners"][a].index(b)]
    ac = slots[first, 0] if module is rim else first
    for side in ("lo", "hi"):
        tape[side][t, ab] += 4
    row = read()[i]
    assert abs(row[6]-base[i, 6]) == pytest.approx(4/sqrt(18))
    np.testing.assert_array_equal(row[10:], base[i, 10:])

    # Reflection about the previous close flips only the high bit. It
    # preserves the contrast and the folded-normal randomizer.
    eps = (tape["lo"][t, ac]+tape["hi"][t, ac])/2-tape["close"][t-1, ac]
    for side in ("lo", "hi"):
        tape[side][t, ac] -= 2*eps
    reflected = read()[i]
    assert int(reflected[11]) == int(row[11]) ^ 2
    assert reflected[10] == pytest.approx(erf(abs(eps)/sqrt(12)))
    assert reflected[12] == row[12]

    before = read()
    tape["rate"][:, :, 2:] = 0.
    blank = read()
    np.testing.assert_array_equal(blank[:, :9], before[:, :9])
    np.testing.assert_array_equal(blank[:, 9], 1.)
    np.testing.assert_array_equal(blank[:, 10:12], before[:, 10:12])
    assert np.any(before[:, 12] != blank[:, 12])


@pytest.mark.parametrize("module", [rim, aperture])
def test_replay_conditional_scores_and_controls(samples, module):
    saved = json.loads((HERE/(module.__name__.split(".")[-1]+".json")).read_bytes())
    for panel in ("L1", "L2", "shorter"):
        level = "L1" if panel == "L1" else "L2"
        group = [trial for key, trial in samples[module].items()
                 if key.startswith(level) and (panel != "shorter" or key != saved["omit"])]
        out = rim.panel(group)
        assert out["gate"] == pytest.approx(saved[panel]["gate"], abs=1e-8)
        assert out["gate"]["n"] == out["opening"]["n"]+out["later"]["n"]
        assert out["joint"] == saved[panel]["joint"]
        for suffix in ("reference", "reversed", "half"):
            field = "flag_nats_"+suffix
            assert out[field] == pytest.approx(saved[panel][field], abs=1e-8)


def test_same_admissions_for_entropy_and_tick_check(samples):
    group = [d for k,d in samples[aperture].items() if k.startswith("L2-")]
    for d in group:
        h = np.array([e[9] for e in d["events"] if e[7]])
        np.testing.assert_allclose(np.exp(-rim.S*(2*np.array(d["intensity"])+3)),h)
    report = aperture.clock(group)
    assert report["n"]==rim.panel(group)["gate"]["outer"]
    saved = json.loads((HERE/"aperture.json").read_bytes())["L2"]["admitted_counter"]
    assert report["count"]==saved["count"]
    assert report["reference"]==pytest.approx(saved["reference"])
