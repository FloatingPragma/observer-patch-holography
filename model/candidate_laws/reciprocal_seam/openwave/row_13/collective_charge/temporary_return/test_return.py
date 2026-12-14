"""Independent field, reader and receipt controls for the returned excursion."""

from copy import deepcopy
from fractions import Fraction as F
from hashlib import sha256
import json
from math import copysign

import numpy as np
import pytest

from ....row_29.forced_step.forced_step import advance, face_step
from . import measure, reader, verify


@pytest.fixture(scope="module")
def result():
    return json.loads(measure.RESULT.read_bytes())


@pytest.fixture(scope="module")
def independent():
    return verify.reconstruct()


def test_exhaustive(result, independent):
    verify.verify(result, independent)
    # Arithmon's exploratory run of 12 December is regression provenance.
    exact = result["census"]
    assert exact["count"] == 69168
    assert [len(exact["zero_cases"][str(n)]) for n in (131, 132, 133)] == [16, 4, 0]
    assert exact["extrema"]["133"] == {
        "min": "1/14580",
        "ties": [{"case": [41, 61, 130, 131], "shifts_A_B": [["0", "1/14580"]]}],
    }
    assert exact["extrema"]["joint"]["ties"][0]["case"] == [46, 64, 16, 17]
    assert abs(float(F(exact["extrema"]["joint"]["min"])) - 0.0011504485001) < 1e-13


def test_signed_first_order():
    corners, sides, rows = verify.wiring()
    chart, _, _ = measure.geometry()
    law = face_step(chart)
    for source, receiver in [((78, 20), (9, 37)), ((41, 61), (40, 56))]:
        # A visitor writes minus from the lower address and plus from the higher.
        kwargs = {"trajectory": True, "initial_current": -1 if source[0] < source[1] else 1}
        route, scale = verify.response(source, corners, sides, rows, 3, **kwargs)
        reversed_route, _ = verify.response(source, corners, sides, rows, 3,
                                           reverse=True, **kwargs)
        normalized_twice, other_scale = verify.response(source, corners, sides, rows, 3,
                                                       extra_nine=True, **kwargs)
        e = [F(route[0][0][edge]) for edge in chart.seams]
        b = [F(0)]*chart.faces
        area_map = {}
        for edge, (l, r) in sides.items():
            a, z = (f for f, _ in chart.sides[chart.index[edge]])
            assert area_map.setdefault(l, a) == a
            assert area_map.setdefault(r, z) == z
        sums = [F(0)]
        for tick, (electric, flux) in enumerate(route):
            assert [F(electric[edge], scale**tick) for edge in chart.seams] == e
            assert all(F(p, 3*scale**tick) == b[area_map[i]]*chart.areas[area_map[i]]
                       for i, p in enumerate(flux))
            sums.append(sums[-1] - e[chart.index[receiver]]/18)
            e, b = advance(law, e, b)
        assert any(reversed_route[1][0][edge] != route[1][0][edge] for edge in sides)
        assert reversed_route[1][1] == route[1][1]  # Pure electric kick, zero initial flux.
        f, g = sides[tuple(sorted(source))]
        paired = {**kwargs, "initial_flux_pair": (f, g)}
        mixed, _ = verify.response(source, corners, sides, rows, 1, **paired)
        reversed_mixed, _ = verify.response(source, corners, sides, rows, 1, reverse=True, **paired)
        assert mixed[1][1] != reversed_mixed[1][1]
        altered = corners.copy()
        altered[f] += 1
        changed, changed_scale = verify.response(source, altered, sides, rows, 1, **kwargs)
        assert any(F(changed[1][0][edge], changed_scale) != F(route[1][0][edge], scale)
                   for edge in sides)
        assert any(F(normalized_twice[1][0][edge], other_scale) != F(route[1][0][edge], scale)
                   for edge in sides)
        if source == (78, 20):
            assert sums[1:3] == [0, F(-1, 135)]
        else:
            assert [sums[k+1]-sums[k] for k in range(3)] == [0, 0, F(1, 14580)]
    # The geometry diagnostic compares normalized powers with the runbook.
    _, _, den, diagnostics = measure.impulse_tables(chart, [(41, 61)])
    assert den > 0
    assert [(g["L"], g["L_squared"]) for g in diagnostics["geometry"]] == [
        ("0", "-2/135"), ("0", "0"), ("0", "1/810")
    ]
    assert diagnostics["geometry"][-1]["paths"] == [
        [[41, 43], "-1/162"], [[41, 58], "1/135"],
    ]


def test_reader_and_denominator(result):
    c = result["chronology"]
    witness = c["raw"]["41,61,130,131,133"]
    for grid in ("eight", "nine"):
        z, blank, ratio = reader.compare(grid, measure.decode_raw(grid, witness["products"]),
                                        measure.decode_raw(grid, c["reference"]["133"]))
        assert np.min(np.abs([z, blank])) > .82
        np.testing.assert_allclose(ratio, np.exp(1j*np.array([1, -1])/14580),
                                   atol=1e-10, rtol=0)
        changed = {mask: [xx, yx, xy, yy] for mask, (xx, xy, yx, yy) in
                   measure.decode_raw(grid, witness["products"]).items()}
        _, _, swapped = reader.compare(grid, changed, measure.decode_raw(grid, c["reference"]["133"]))
        assert abs(swapped[1] - ratio[1]) > 1e-4
        # A pulse/sign substitution must fail a signed comparison even at fixed norm.
        assert abs(np.conj(ratio[1])-ratio[1]) > 1e-4
    assert reader.mean(3, 1, 6) == .2
    assert reader.mean(0, 0, 4) == 0
    assert not reader.accepted([[6, 0], [4, 5]], [0]*8)
    assert not reader.accepted([[4, 5], [5, 4]], [-1]+[0]*7)
    assert reader.accepted([[5, 4], [4, 5]], [1, -1]+[0]*6)
    assert c["cases"] == 200 and c["both_orders"]
    np.testing.assert_allclose(c["controls"]["omitted_return"]["boundary_sums"], [-1]*4,
                               atol=1e-10, rtol=0)


def test_return_tick_and_link_sign():
    chart, _, _ = measure.geometry()
    tables, _, den, _ = measure.impulse_tables(chart, [(41, 61)])
    samples = tables[41, 61]
    good = measure.difference(samples, 133, 130, 131)
    assert [F(v, den) for v in good] == [0, F(1, 14580)]
    assert measure.difference(samples, 133, 131, 132) == (0, 0)
    assert measure.difference(samples, 133, 130, 130) == (0, 0)
    assert measure.difference(samples, 133, 130, 132)[1] == good[1]
    # An early, less local excursion distinguishes a one-tick return shift alone.
    assert measure.difference(samples, 133, 16, 17) != measure.difference(samples, 133, 16, 18)
    # Change just the return write to the outgoing sign.
    wrong_return = tuple(a+b for a, b in zip(samples[133-16], samples[133-17], strict=True))
    assert wrong_return != measure.difference(samples, 133, 16, 17)
    reversed_samples = [tuple(-v for v in point) for point in samples]
    assert measure.difference(reversed_samples, 133, 130, 131) == tuple(-v for v in good)


def test_receipt_mutants(result, independent):
    changes = [
        lambda x: x["contract"].update(law="Reciprocal Seam v4"),
        lambda x: x["contract"].update(step=["simultaneous"]),
        lambda x: x["census"].update(count=x["census"]["count"] - 1),
        lambda x: x["census"]["zero_cases"]["131"].append(x["census"]["zero_cases"]["131"][0]),
        lambda x: x["census"]["extrema"]["133"].update(min="1/2"),
    ]
    for change in changes:
        mutant = deepcopy(result)
        change(mutant)
        # Internally refreshed digest cannot make a false summary pass exact reconstruction.
        mutant["census"]["ordered_sha256"] = sha256(measure.encode(mutant["census"]).encode()).hexdigest()
        with pytest.raises(ValueError):
            verify.verify(mutant, independent)


def test_saved_products_mutation(result):
    c = result["chronology"]
    witness = deepcopy(c["raw"]["41,61,130,131,133"]["products"])
    ref = c["reference"]["133"]
    witness["eight"][0]["means"][0] += .01
    _, _, ratio = reader.compare("eight", measure.decode_raw("eight", witness),
                                measure.decode_raw("eight", ref))
    assert np.max(abs(ratio - np.exp(1j*np.array([1, -1])/14580))) > 1e-4


def test_changed_chart_with_refreshed_case_digest(result, independent, monkeypatch):
    corners, sides, rows = verify.wiring()
    a, b = sides[41, 61]
    assert corners[a] != corners[b]
    corners[a], corners[b] = corners[b], corners[a]
    monkeypatch.setattr(verify, "wiring", lambda: (corners, sides, rows))
    changed = verify.reconstruct()
    assert changed["ordered_sha256"] != independent["ordered_sha256"]
    # The mutant has a digest obtained by serializing its own exact cases.
    counterfeit = deepcopy(result)
    counterfeit["census"].update(changed)
    verify.verify(counterfeit, changed)
    with pytest.raises(ValueError, match="Independent census differs"):
        verify.verify(counterfeit, independent)


def test_receipt_allows_last_decimal_chronology_variation(result):
    replay = deepcopy(result)
    chronology = replay["chronology"]
    witness = chronology["raw"]["41,61,130,131,133"]
    controls = chronology["controls"]
    samples = [
        chronology["reference"]["133"]["eight"][0]["means"],
        witness["products"]["nine"][0]["means"],
        witness["gates"][0]["outward"],
        witness["z"][0],
        witness["reference_z"][0],
        witness["ratios"][0],
        witness["contrasts"],
        witness["angles"],
        controls["mixture"]["raw"]["eight"][0]["means"],
        controls["mixture"]["ratio"][0],
        controls["mixture"]["contrast_loss"],
        controls["omitted_return"]["boundary_sums"],
        controls["omitted_return"]["raw"]["nine"][0]["means"],
        controls["setting_aware"]["fixed"][0],
        controls["setting_aware"]["disclosed"][0],
    ]
    for array in samples:
        array[0] = round(array[0] - 2e-12, 12)
    measure.check_receipt(measure.encode(replay), measure.encode(result))


def test_receipt_normalizes_signed_zero(result):
    replay = deepcopy(result)
    ratio = replay["chronology"]["controls"]["mixture"]["ratio"][0]
    assert ratio[1] == 0.0
    ratio[1] = -copysign(0.0, ratio[1])
    assert measure.encode(replay) != measure.encode(result)
    measure.check_receipt(measure.encode(replay), measure.encode(result))
    assert copysign(1, measure.rounded([-1e-14])[0]) == 1


def test_receipt_rejects_excessive_drift(result):
    replay = deepcopy(result)
    ratio = replay["chronology"]["controls"]["mixture"]["ratio"][0]
    ratio[0] = round(ratio[0] + 3e-12, 12)
    with pytest.raises(ValueError, match=r"chronology\.controls\.mixture\.ratio\.0\.0"):
        measure.check_receipt(measure.encode(replay), measure.encode(result))


def test_receipt_requires_exact_metadata_and_bounds(result):
    changes = [
        (("census", "count"), 69167),
        (("census", "zero_cases", "131", 0, 0), 42),
        (("census", "extrema", "133", "min"), "2/29160"),
        (("census", "ordered_sha256"), "0"*64),
        (("contract", "law"), "Reciprocal Seam v4"),
        (("chronology", "cases"), 200.0),
        (("chronology", "both_orders"), 1),
        (("chronology", "raw", "41,61,130,131,133", "gates", 0, "accepted"), False),
        (("chronology", "reference", "133", "eight", 0, "mask", 0), 1),
        (("chronology", "max_ratio_error_upper"), 2e-12),
        (("precision", "budgets", "nine", "schedule", "133", "sufficient_mean_error"),
         result["precision"]["budgets"]["nine"]["schedule"]["133"]["sufficient_mean_error"] + 1e-12),
    ]
    for path, replacement in changes:
        replay = deepcopy(result)
        node = replay
        for key in path[:-1]:
            node = node[key]
        assert measure.encode(node[path[-1]]) != measure.encode(replacement), path
        node[path[-1]] = replacement
        with pytest.raises(ValueError, match=r"receipt drifted at"):
            measure.check_receipt(measure.encode(replay), measure.encode(result))


def test_receipt_rejects_non_finite_measurements():
    template = '{"chronology":{"controls":{"mixture":{"ratio":[[1.0,%s]]}}}}'
    for token in ("NaN", "Infinity", "-Infinity", "1e309"):
        with pytest.raises(ValueError, match="Non-finite"):
            measure.check_receipt(template % "0.0", template % token)
    with pytest.raises(ValueError, match="Non-finite"):
        measure.rounded([float("nan")])
