"""Direct seam evolution and independent tests of the optical clock comparisons."""

from fractions import Fraction
import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_29.finite_pulse import STEP, sides
from model.candidate_laws.reciprocal_seam.openwave.row_29.wave_clock import tangent
from model.candidate_laws.reciprocal_seam.openwave.row_21.signal_order import phase_frame as frame


def test_native_port_readers_recover_all_translated_strip_records():
    size = 8
    _, faces, edges = tangent(size)
    for winding in ((1, 0), (1, 2)):
        coords = {site: (winding[0]*site[0]+winding[1]*site[1]) % size for site in faces}
        phases = 2*np.pi*np.arange(size)/size
        for component, pattern in enumerate((np.cos(phases), np.sin(phases))):
            circuits = np.rint(max(frame.MIN_CIRCUITS, 2*size**2)*pattern).astype(int)
            flux = dict.fromkeys(edges, 0)
            for site, rim in faces.items():
                for a, b in sides(rim):
                    flux[min(a,b), max(a,b)] += (3 if a < b else -3)*int(circuits[coords[site]])
            field = ElectricField(edges, flux, faces=faces.values())
            observed = dict.fromkeys(faces, Fraction(0))
            for tick, record in enumerate(frame.face_records(size, winding, 5)):
                if tick:
                    for site, rim in faces.items():
                        observed[site] -= STEP*sum(field.read(a, b) for a, b in sides(rim))
                    field.step(STEP)
                np.testing.assert_allclose([float(q) for q in observed.values()],
                                           [record[component, i] for i in coords.values()],
                                           atol=2e-7, rtol=0)


def test_launch_resolution_survives_fine_refinement():
    with pytest.raises(ValueError, match="no finite phase amplitude"):
        frame.read_winding(np.zeros(8))
    assert frame.read_winding(np.ones(8)) == 0
    rows = frame.face_records(65536, (1, 0), 1)
    next(rows)
    cosine, sine = next(rows)
    assert frame.read_winding(cosine+1j*sine) == 1


def test_finite_common_clock_matches_the_measured_optical_origin():
    record = frame.result()
    for panel in record["panels"]:
        n = panel["period"]
        wave = panel["held_waveform"]
        finite = wave["measured_phase_frame"]
        x = np.array(wave["receiver_columns"])
        t = wave["update"]
        a = 2*np.pi/n

        def frequency(winding):
            return 2*np.arcsin(float(STEP)*np.sqrt(2)*np.sin(a*winding/2))

        # Solve the two detected train phases directly, without using the
        # coordinate matrix or assigning the limiting origin speed to the clock.
        wr, wl, w0 = (frequency(k) for k in (9, 1, 3))
        origin = (wr-wl)*t/(10*a)
        ruler = (10*a*x-(wr-wl)*t)/(6*a)
        moving_time = ((wr+wl)*t-8*a*x)/(2*w0)
        origin_time = ((wr+wl)*t-8*a*origin)/(2*w0)
        assert abs(origin-finite["origin_column_at_read"]) < 1e-7
        assert abs(origin_time-finite["origin_elapsed_updates"]) < 1e-7
        assert abs(origin_time-0.6*t) > .005

        def predict(clock):
            return sum(weight*np.cos(a*k*ruler)*np.cos(frequency(k)*clock-phase)
                       for k, weight, phase in ((6, 2/3, .31), (9, 1/3, .91)))

        np.testing.assert_allclose(finite["forecast"], predict(moving_time), atol=6e-8, rtol=0)
        np.testing.assert_allclose(finite["common_time_forecast"], predict(origin_time), atol=6e-8, rtol=0)
        for expected, error_key in ((predict(moving_time), "max_error"),
                                    (predict(origin_time), "max_common_time_error")):
            error = max(abs(expected-wave["measured"]))
            assert abs(error-finite[error_key]) < 2e-7
        assert finite["max_error"] <= finite["uniform_error_ceiling"]
        if n == 512:
            assert finite["max_error"] < .014 < finite["uniform_error_ceiling"] < .038
            assert finite["max_common_time_error"] > .898


def test_held_comparisons_and_boost_composition():
    record = frame.result()
    assert matches(frame.OUT, record)
    errors = []
    for panel in record["panels"]:
        boosted, inverse = panel["frames"][2:]
        assert boosted["equal_time_spacing_ratio"] == inverse["equal_time_spacing_ratio"] == .6
        assert abs(boosted["speed_fraction"] + inverse["speed_fraction"]) < 1e-8
        assert boosted["equal_lab_time_clock_product_real"] == -1
        x, y = boosted["two_local_clock_product"]
        assert abs(complex(x, y)+1) < .001
        finite_error = boosted["lorentz_matrix_error"]
        assert 0 < finite_error <= boosted["uniform_matrix_error_ceiling"]
        errors.append((finite_error, panel["composition_error"], panel["inverse_error"]))
        wave = panel["held_waveform"]
        assert max(abs(np.array(wave["two_sample_local_readings"])-wave["measured"])) < .00003
        residuals = abs(np.array(wave["measured"]) - wave["lorentz_forecast"])
        assert abs(max(residuals)-wave["max_lorentz_error"]) < 2e-7
        assert max(residuals) <= wave["uniform_error_ceiling"]
    errors = np.array(errors)
    assert np.all(errors[1:] < .27*errors[:-1])
    fine = record["panels"][-1]
    assert abs(fine["frames"][2]["moving_origin_tick_rate"] - .6) < .0001
    wave = fine["held_waveform"]
    assert wave["max_lorentz_error"] < .017 < wave["uniform_error_ceiling"] < .032
    assert wave["max_common_slice_error"] > .89
    for wave in fine["held_probes_in_three_to_one_frame"]:
        assert abs(wave["frequency_in_measured_frame"] - wave["continuum_doppler_forecast"]) < .003
        assert abs(wave["fractional_null_residual"]) < .005
    coarse = record["panels"][0]["held_probes_in_three_to_one_frame"]
    assert max(abs(w["fractional_null_residual"]) for w in coarse) > .25
    front = record["sharp_circuit_front"]
    assert [row["first_update"] for row in front] == list(range(1, 7))
    assert [Fraction(row["first_magnetic_contrast"]) for row in front] == [
        Fraction(1, 9**j) for j in range(6)]
