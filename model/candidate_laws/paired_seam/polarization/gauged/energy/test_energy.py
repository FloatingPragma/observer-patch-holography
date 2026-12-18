"""Check the charge ledger, clock contrasts and inference without a target input."""

from dataclasses import replace
from itertools import permutations

import numpy as np
import pytest
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from .....reciprocal_seam_v6.geometry import load_sphere
from ...law import Law, hopping
from ..lapse.path import HOMES, system
from ..law import prices
from .balance import Relative, ratios, weigh
from .experiment import calculate
from .law import G, Repair, generator, strengths
from .multiplet import launch, reduced, words
from .path import TICKS, compare, prepare, record, source_vector, wiring
from .reader import Band, read
from .spheres import addresses, axes, comparison, observe


def includes(band, value):
    assert band.low <= value <= band.high


@pytest.fixture(scope="module")
def moving():
    return calculate()


def test_zero_interaction_and_energy_difference():
    t = wiring()
    assert abs(generator(t, Repair(0))-system(t, 0.)).max() < 1e-13
    h = generator(t)
    assert h.shape == (7776, 7776)
    assert abs(h-h.T).max() < 1e-14
    a, b = [prepare((s,)*4)[:, 2] for s in (1, -1)]
    assert a @ (h @ a) - b @ (h @ b) == pytest.approx(72.)
    with pytest.raises(ValueError):
        generator(t+np.eye(3)[::-1])
    with pytest.raises(ValueError):
        Repair(branch="centre")


@pytest.mark.parametrize("repair", [Repair(), Repair(branch="global"), Repair(0)])
def test_orbit_sum_intertwines_full_generator(repair):
    # Independent projection with explicit colour permutations and no occupation factors.
    rows, cols, data = [], [], []
    for k, colour in enumerate(words(6)):
        orbit = set(permutations(colour))
        for p in orbit:
            for j in range(6):
                rows.append(np.ravel_multi_index((*p, j), (6,)*4))
                cols.append(6*k+j)
                data.append(1/np.sqrt(len(orbit)))
    expand = coo_matrix((data, (rows, cols)), shape=(1296, 336)).tocsr()
    h = generator(wiring(), repair, probe=False)
    assert abs(h @ expand-expand @ reduced(wiring(), repair)).max() < 5e-14
    for c, w in ((1, -1), (-1, 1)):
        np.testing.assert_allclose(expand @ launch(1, 0, c, w), source_vector((c, c, c, w)))


def test_tilt_split_and_departure_by_direct_evolution():
    t = wiring()
    h = generator(t)
    start = prepare((1, -1, 1, 1), (0, 0, 0, 1))
    records = record(t, h, start)
    # Prepare the two opposite split inputs explicitly.
    a, b = start[:, 1], start[:, 2]
    arms = np.column_stack((a, (a+1j*b)/np.sqrt(2), (a-1j*b)/np.sqrt(2)))
    u = expm_multiply(-29j*TICKS[1]*h, arms).reshape(-1, 3, 2, 3)[:, 1]
    row = records[16]
    assert row.tilt[-1] == pytest.approx(-2*np.vdot(u[:, 0, 0], u[:, 1, 0]).imag, abs=1e-13)
    p = np.sum(abs(u)**2, axis=(0, 1))
    assert row.split[12][-1] == pytest.approx((p[1]-p[2])/2, abs=1e-13)
    v = expm_multiply(-40j*TICKS[1]*h, a).reshape(-1, 3, 2)[:, 1]
    assert row.home[-1] == pytest.approx(np.linalg.norm(v)**2, abs=1e-13)
    bad = replace(row, tilt=tuple(.9*v for v in row.tilt))
    with pytest.raises(ValueError):
        compare(t, {**records, 16: bad}, 2e-12)
    with pytest.raises(ValueError):
        read(replace(row, home=row.home[:-1]), 2e-12)


def test_inverse_and_operator_variance(moving):
    for band, m in zip(moving["readings"]["in_flux_steps"], strengths()[:4], strict=True):
        includes(band, 2*m)
        assert band.high-band.low < .002
    includes(moving["third_step_prediction"], prices()[3]/256)
    includes(moving["third_step_check"], prices()[3]/256)
    for trial in moving["trials"]:
        comparison_row = trial["comparison"]
        includes(comparison_row["mixing_from_far_edge"], 12.)
        assert set(comparison_row["responses"]) == set(HOMES)
    t = wiring()
    g = (G[0]+G[1])/2
    # The four flipped or hopped source orbitals are mutually orthogonal.
    variance = 4*((g[0]*t[0, 0])**2 + ((g[0]+g[1])*t[1, 0]/2)**2)/256**2
    for s, trial in zip((1, -1), moving["trials"][:2], strict=True):
        row = trial["comparison"]
        d = 1-s*36/256
        includes(row["far_over_zero"], 1/d)
        excess = row["responses"][0].excess
        includes(excess, t[0, 1]**2*variance/(12*d)**2)
        assert excess.low > 0
    pairs = [tuple(ratios(t["comparison"]) for t in moving["trials"][k:k+2])
             for k in range(0, 8, 2)]
    pairs[0] = (Relative(Band(1., 1.), pairs[0][0].far), pairs[0][1])
    with pytest.raises(ValueError):
        weigh(pairs, moving["first_step"])


def test_move_all_five_exchange_values():
    control = (7., 8.5, 6.1, 10.15, 11.)
    changed = calculate(control=control)
    includes(changed["probe_from_first_preparation"], control[4])
    for m, band in zip(control[:4], changed["readings"]["in_flux_steps"], strict=True):
        includes(band, 2*m)
        assert band.high-band.low < .003


@pytest.mark.parametrize("repair", [Repair(0), Repair(branch="global")])
def test_no_absolute_reading_from_a_missing_standard(repair):
    data = calculate(repair)
    includes(data["first_step"], 0.)
    assert data["readings"]["in_flux_steps"] is None
    if repair.coupling:
        for band in data["readings"]["charged_weak_over_colours"]:
            includes(band, 1.5)
    else:
        assert data["readings"]["charged_weak_over_colours"] is None
        for trial in data["trials"]:
            includes(trial["comparison"]["responses"][0].excess, 0.)


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_held_whole_sphere(level):
    out = comparison(level)
    for m, band in zip(strengths()[:4], out["readings"]["in_flux_steps"], strict=True):
        includes(band, 2*m)
        assert band.high-band.low < 1.
    for trial in out["trials"]:
        assert set(trial["comparison"]["responses"]) == set(out["homes"])
        includes(trial["comparison"]["mixing_from_far_edge"], 12.)


def test_complex_axis_from_explicit_held_launch():
    g = load_sphere(1)
    homes = addresses(g)
    t = hopping(g)
    _, pairs = axes(t, homes)
    b = Law().matter(t, "weak", np.full(g["n"], 2))
    bound = abs(b).sum(axis=1).max()
    row = observe(b, homes, pairs, bound, (.01,)*3)[0]
    i, j, phase = pairs[0, 1]
    n = 2*g["n"]
    arms = np.zeros((2*n, 4), complex)
    for l, (parity, sign) in enumerate(((0, 1), (0, -1), (1, 1), (1, -1))):
        arms[n*parity+i, l] = 1
        arms[n*parity+2*homes[1]+j, l] = sign*1j*phase
    u = expm_multiply(-.29j*b, arms/np.sqrt(2))
    p = np.sum(abs(u[[0, 1, n, n+1]])**2, axis=0)
    assert row.split[homes[1]][-1] == pytest.approx((p[0]-p[1]-p[2]+p[3])/4, abs=1e-13)
