"""Independent checks on both planar receivers and the common chart."""

import numpy as np
import pytest

from . import pair_optics as pair
from .test_motion import same, saved


def test_two_survey_readers():
    out = pair.make()
    same(out, saved("pair_optics"))
    assert out["count"] == 11778 and out["secants"] == 11777
    assert out["fit"]["minimum_eigenvalue_lower"] > 0.99999999
    assert out["fit"]["projection_error"] < 6.83e-8
    assert out["fit"]["orthogonal_allowance"] < 0.00139
    trans = out["transformation"]
    assert abs(trans["material_units_per_field_unit"] - 2 * pair.dest.B) < 1e-10
    assert trans["largest_position_discrepancy"] < 1e-9
    assert trans["largest_velocity_discrepancy_per_booking"] < 1e-10
    check = out["checks"]
    assert check["least_effect_of_reversing_one_pair"] > 207.99
    assert min(check["removed_axis"]) > 210
    assert check["one_bulk_pulse_error"] > 0.04
    assert check["later_complex_error"] < 2e-11
    filters = out["momentum_filters"]
    assert [q["above_one_part_in_a_million"] for q in filters] == [294, 198, 0, 0, 294]
    assert filters[-1]["max_target_for_this_centre"] < 4e-8


def locations(data):
    source, board, routes = pair.dest.read()
    assert data["manifest_sha256"] == source["manifest_sha256"]
    assert data["bookings_sha256"] == pair.dest.PIN
    names = [routes["reports"][j][1] for j in data["ids"]]
    sites = board["ab"][np.searchsorted(board["names"], names)].astype(int)
    # Axial and transverse coordinates of each of the two named sightings.
    along = sites.sum(axis=2)
    assert np.all(along[:, 0] == along[:, 1])
    across = np.sort(sites[:, :, 0] - sites[:, :, 1], axis=1)
    return np.stack((np.sqrt(3) * along, across), axis=2) / 2


def test_every_ratio_from_closed_planar_integrals():
    data = saved("pair_optics_source")
    pos = locations(data)
    refs = pos[np.searchsorted(data["ids"], data["refs"])]
    end = np.concatenate((refs, refs[-1:, ::-1]))
    d = ((pos[:, None] - end) ** 2).sum(axis=-1)
    table = np.column_stack((data["columns"], data["reverse_last"]))
    recorded = np.array(data["ratios"])[table] / data["digits"]
    for j, t in enumerate((16, 32)):
        z = np.prod(np.sqrt((16**2 + d) / (complex(16, t) ** 2 + d)), axis=-1)
        raw = recorded[:, :, 2 * j] + 1j * recorded[:, :, 2 * j + 1]
        assert np.max(abs(z - raw)) < pair.TOL
    # Exclude all later lags, fifth readings and the bank reversal.
    data["columns"] = np.array(data["columns"])[:, :4].tolist()
    data["ratios"] = np.array(data["ratios"])[:, :2].tolist()
    del data["reverse_last"]
    xyz, _, _ = pair.optics(data)
    p = np.column_stack((pos.mean(axis=1), np.diff(pos[:, :, 1], axis=1) / 2))
    assert np.max(abs(np.abs(p - p[0]) - abs(xyz))) < 1e-9
    with pytest.raises(ValueError, match="Plane"):
        pair.frame(np.zeros((4, 4)), np.arange(4))
    with pytest.raises(ValueError, match="gain"):
        pair.range2(np.zeros(1, dtype=complex), 16)


def test_fraction_filter_by_series_in_the_cross_term():
    data = saved("pair_optics_source")
    source = saved("pair_share_source")
    pos = locations(data)
    i = np.searchsorted(data["ids"], source["report"])
    d = ((pos[i] - pos[data["ids"].index(5385)]) ** 2).sum(axis=2)
    q = d.mean(axis=1)
    c = (d[:, 1] - d[:, 0]) / 2
    # Integrate sin(theta)^k recursively. For these ranges the Taylor
    # series converges uniformly. Avoid either leg quadrature.
    for (u, delta), row in zip(source["bands"], source["readings"], strict=True):
        a, b = np.arcsin([u - delta, u + delta])
        weights = [1.0, (np.cos(a) - np.cos(b)) / (b - a)]
        for k in range(2, 52):
            term = (
                (u - delta) ** (k - 1) * np.cos(a) - (u + delta) ** (k - 1) * np.cos(b)
            ) / (b - a)
            weights.append(((k - 1) * weights[-2] + term) / k)

        def integral(h, q=q, c=c, weights=weights):
            p = 1 / (q + complex(16, h) ** 2)
            assert np.max(abs(c * p)) < 0.45
            return p * np.polynomial.polynomial.polyval(c * p, weights)

        x, y = np.asarray(row).T / source["digits"]
        assert abs(x + 1j * y - integral(32) / integral(0)).max() < 1e-12
