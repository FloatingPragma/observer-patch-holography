"""Local work and field occupation after a tagged charge has gone out and returned."""

import argparse
from hashlib import sha256
import json
from math import exp, log, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.stats import beta, chi2, norm

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...row_30.cap_reading import measure as reader
from ..charged_recoil_grating.measure import compare

HERE = Path(__file__).resolve().parent
KAPPA = 18
SHOTS = 2**20
TAIL = 1e-5
H = 1 / 3
MOUNT = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
)


def source(archive):
    wiring, events = reader.read_run(archive, 1)
    orig = reader.LAW / "runs/level1-seed2026120113.npz"
    with np.load(orig, allow_pickle=False) as blob:
        rows = blob["primary_rows"]
    candidates = sorted(
        (e["charged_receiver"], int(b), e)
        for e in events
        for i, b in enumerate(wiring["peers"][e["charged_receiver"]])
        if wiring["enrolled"][e["charged_receiver"], i] and rows[b, 1] == 0
    )
    a, b, e = candidates[0]
    other = next(p for p in e["owners"] if p != a)
    assert (a, b, other) == (10, 13, 11) and tuple(rows[[a, other], 0]) == (2, 0)
    terms = repair_terms(6, 0)
    for picked in ((5, 4), (4, 5)):
        assert (
            2 * sum(t.amplitude**2 for t in terms if (t.left, t.right) == picked) == 1
        )
    currents = []
    for stock in (5, 4):
        fwd = swap_term(stock, 0, 0)
        back = swap_term(fwd.left, fwd.right, fwd.flux)
        assert (fwd.left, fwd.right, back.left, back.right, back.flux) == (
            0,
            stock,
            stock,
            0,
            0,
        )
        assert fwd.flux == -CHARGE_THIRDS[stock]
        currents.append(int(fwd.flux))
    return wiring, dict(
        birth=e,
        other=other,
        receiver=b,
        measured_shifts_in_thirds=currents,
        release=reader.RELEASE,
        manifest_sha256=reader.MANIFESTS[1],
        archive_sha256=sha256(orig.read_bytes()).hexdigest(),
    )


def run(archive, ldc):
    sys.path[:0] = [
        str(ldc / "science/sphere_light"),
        str(ldc / "science/sphere_vacuum"),
    ]
    from chart import build
    from light import Stepper
    from vacuum import Vacuum

    w, event = source(archive)
    chart = build(w)
    assert chart.F == 27 and chart.S == 105
    C = chart.C.toarray()
    D = np.zeros((w["owners"], chart.S), int)
    D[chart.seam_a, np.arange(chart.S)] = 1
    D[chart.seam_b, np.arange(chart.S)] = -1
    assert not (D @ C).any()
    source_owner = event["birth"]["charged_receiver"]
    destination = event["receiver"]
    s = int(
        np.flatnonzero(
            (chart.seam_a == source_owner) & (chart.seam_b == destination)
        ).item()
    )
    # Reference stocks (three distinct colours) support the initial Gauss field.
    references = [75, 76, 77]
    charge = np.zeros(w["owners"])
    charge[references] = [CHARGE_THIRDS[i] for i in (1, 2, 3)]
    charge[source_owner] = CHARGE_THIRDS[5]
    background = np.linalg.lstsq(D, charge, rcond=None)[0]
    np.testing.assert_allclose(D @ background, charge, atol=2e-13)
    np.testing.assert_allclose(C.T @ background, 0, atol=2e-13)
    # First address-ordered seam disjoint from the tag and sharing a field face.
    remote = next(
        k
        for k in range(chart.S)
        if C[s] @ C[k]
        and not {chart.seam_a[k], chart.seam_b[k]}.intersection(
            (source_owner, destination)
        )
    )
    d = event["measured_shifts_in_thirds"][0]
    impulse = np.zeros(chart.S)
    impulse[s] = d
    transported = charge.copy()
    transported[[source_owner, destination]] = transported[[destination, source_owner]]
    np.testing.assert_allclose(D @ (background + impulse), transported, atol=2e-13)
    step = Stepper(chart)
    vac = Vacuum(C.T @ C, chart.area())
    lam, om = vac.w, vac.omega
    angles = 2 * np.arcsin(H * np.sqrt(lam) / 2)
    response = vac.U.T @ (C[s] / np.sqrt(chart.area()))
    # Independent spectral filter shape, evaluated for a one-third impulse.
    spectral = response**2 / (2 * lam * om)
    stat = KAPPA * vac.with_centring("potential").Xq(np.arange(chart.F))
    local_sigma = sqrt(float(C[s] @ stat @ C[s]) / SHOTS)
    raw_cov = KAPPA * vac.raw_covariance()[: chart.F, : chart.F]
    remote_sigma = sqrt(float(C[remote] @ raw_cov @ C[remote]) / SHOTS)
    rng = np.random.default_rng(220261210)
    z = norm.isf(TAIL)

    def gaussian(mean, sigma):
        value = float(rng.normal(mean, sigma))
        return [value - z * sigma, value + z * sigma]

    def energy(e, b):
        return (e @ e + (chart.area() * b) @ b - H * b @ (C.T @ e)) / (2 * KAPPA)

    def local_pointer(e, b):
        return e[s] - H * (C[s] @ b) / 2

    # Calibrate each meter gap separately with a 0/1-mode phase standard,
    # using the production field step in raw E and B variables.
    area = chart.area()
    basis_q = vac.U / np.sqrt(area[:, None] * om[None, :])
    basis_e = C @ basis_q
    basis_b = (H / 2) * (C.T @ basis_e) / area[:, None]
    step.step(basis_e, basis_b)
    centered_p = np.sqrt(area[:, None]) * basis_b - (H / 2) * (C.T @ basis_e) / np.sqrt(
        area[:, None]
    )
    sine = -np.diag(vac.U.T @ centered_p) / np.sqrt(om)
    np.testing.assert_allclose(sine, H * om, atol=2e-13)
    calibration_copies = 2**22
    calibration_rng = np.random.default_rng(220261211)
    phase_counts = calibration_rng.binomial(calibration_copies, (1 + sine) / 2)
    phase_mean = phase_counts / calibration_copies
    gap_error = 2 * sqrt(log(2 / TAIL) / (2 * calibration_copies)) / H
    gap_read = (2 * phase_mean - 1) / H
    assert np.min(gap_read - gap_error) > 0

    def number_panel(occ):
        total = float(sum(occ))
        p0 = exp(-total)
        p1 = total * p0
        counts = rng.multinomial(SHOTS, [p0, p1, max(0, 1 - p0 - p1)])
        intervals = [
            [
                float(beta.ppf(TAIL, x, SHOTS - x + 1)) if x else 0.0,
                float(beta.isf(TAIL, x + 1, SHOTS - x)) if x < SHOTS else 1.0,
            ]
            for x in counts
        ]
        # Distinct Fock-meter bank, sufficient statistics for energy per mode.
        modes = rng.poisson(SHOTS * occ)
        lows = np.zeros(len(modes))
        nonzero = modes > 0
        lows[nonzero] = chi2.ppf(TAIL, 2 * modes[nonzero]) / (2 * SHOTS)
        highs = chi2.isf(TAIL, 2 * (modes + 1)) / (2 * SHOTS)
        return dict(
            exact_probabilities=[p0, p1, 1 - p0 - p1],
            counts=counts.tolist(),
            frequency_intervals=intervals,
            quanta_per_mode=modes.tolist(),
            spectral_energy=[
                float((gap_read - gap_error) @ lows),
                float((gap_read + gap_error) @ highs),
            ],
        )

    def acquire(delay):
        field = background + impulse
        magnetic = np.zeros(chart.F)
        pre = local_pointer(background, magnetic)
        for _ in range(delay):
            step.step(field, magnetic)
        post = local_pointer(field, magnetic)
        field -= impulse
        np.testing.assert_allclose(D @ field, charge, atol=3e-13)
        direct = float(energy(field, magnetic) - energy(background, np.zeros(chart.F)))
        local = (d * (pre - post) + d * d) / KAPPA
        shape = 2 * spectral * (1 - np.cos(delay * angles))
        occ = shape * d * d / KAPPA
        np.testing.assert_allclose([local, om @ occ], direct, atol=5e-13, rtol=0)

        # The second leg cancels all of the first longitudinal change.
        radiation = C @ np.linalg.lstsq(C, impulse, rcond=None)[0]
        ctrl = radiation.copy()
        cb = np.zeros(chart.F)
        for _ in range(delay):
            step.step(ctrl, cb)
        np.testing.assert_allclose(ctrl - radiation, field - background, atol=5e-13)
        np.testing.assert_allclose(cb, magnetic, atol=5e-13)

        start, finish = gaussian(pre, local_sigma), gaussian(post, local_sigma)
        work = [
            (d * (start[0] - finish[1]) + d * d) / KAPPA,
            (d * (start[1] - finish[0]) + d * d) / KAPPA,
        ]
        rem = gaussian(field[remote] - background[remote], sqrt(2) * remote_sigma)
        return dict(
            pre_out_pointer=start,
            pre_return_pointer=finish,
            local_work=work,
            field_calorimeter=number_panel(occ),
            exact_work=direct,
            remote_signed_excess=rem,
            remote_nominal=float(field[remote] - background[remote]),
            unit_strength_energy=float(om @ shape),
            unit_strength_total=float(sum(shape)),
        )

    train = acquire(2)
    strength = [v / train["unit_strength_energy"] for v in train["local_work"]]
    assert 0 < strength[0] < d * d / KAPPA < strength[1]
    held = {}
    for delay in (4, 7):
        shape = 2 * spectral * (1 - np.cos(delay * angles))
        mean = np.array(strength) * sum(shape)
        assert 0 < min(mean) < max(mean) < 1
        p0 = [exp(-v) for v in reversed(mean)]
        p1 = [v * exp(-v) for v in mean]
        multi = [1 - exp(-v) * (1 + v) for v in mean]
        expected_energy = np.array(strength) * float(om @ shape)
        predictions = [p0, p1, multi]

        def intersects(lhs, rhs):
            return max(lhs[0], rhs[0]) <= min(lhs[1], rhs[1])

        # Predict the remote signed quadrature before opening either held bank.
        remote_shape = vac.U.T @ (C[remote] / np.sqrt(chart.area()))
        raw_return = np.cos(delay * angles) - np.tan(angles / 2) * np.sin(
            delay * angles
        )
        unit_read = float((remote_shape * response / lam) @ (raw_return - 1))
        rem = sorted(unit_read * np.sqrt(np.array(strength) * KAPPA))
        panel = acquire(delay)
        assert all(
            intersects(a, b)
            for a, b in zip(
                predictions, panel["field_calorimeter"]["frequency_intervals"]
            )
        )
        assert intersects(
            expected_energy, panel["field_calorimeter"]["spectral_energy"]
        )
        assert intersects(expected_energy, panel["local_work"])
        np.testing.assert_allclose(unit_read * d, panel["remote_nominal"], atol=2e-13)
        assert intersects(rem, panel["remote_signed_excess"])
        held[str(delay)] = dict(
            predicted_frequencies=predictions,
            predicted_energy=expected_energy.tolist(),
            predicted_remote=rem,
            measurement=panel,
        )
    zero = np.zeros(len(angles))
    neutral_forward = swap_term(4, 0, 0)
    assert neutral_forward.flux == 0
    controls = dict(
        prompt_charge_return=acquire(0),
        moving_neutral=number_panel(zero),
        idle_charge=number_panel(zero),
        charge_free_circulation="same outgoing field in all 26 modes at each delay; by construction D times each control kick vanishes",
    )
    return dict(
        release_and_charge=event,
        reference_colour_owners=references,
        local_owners=[source_owner, destination],
        remote_owners=[int(chart.seam_a[remote]), int(chart.seam_b[remote])],
        action_unit_in_thirds_squared=KAPPA,
        operating_h=H,
        modes=len(angles),
        shots_each_bank=SHOTS,
        action_energy_spacing=om.tolist(),
        mode_calibration=dict(
            shots_each=calibration_copies,
            quadrature_counts=phase_counts.tolist(),
            gap_means=gap_read.tolist(),
            gap_halfwidth=gap_error,
        ),
        step_angles=angles.tolist(),
        training_delay=2,
        training=train,
        inferred_impulse_squared_per_action=strength,
        held=held,
        controls=controls,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, default=MOUNT)
    p.add_argument(
        "--ldc", type=Path, default=reader.LAW.parents[3] / "large-defect-collider"
    )
    p.add_argument("--verify", action="store_true")
    a = p.parse_args()
    data = run(a.archive, a.ldc)
    if a.verify:
        compare(data, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified charge custody, the local field-work ledger and both held radiative forecasts."
        )
    else:
        print(json.dumps(data, indent=2))
