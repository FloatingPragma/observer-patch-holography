"""Coherent two-site weighing attempt with the emitted negative stock in the charged contact."""

import argparse
from functools import cache
from hashlib import sha256
import json
import subprocess
from fractions import Fraction
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.observer_tests.photon.charge_loop_quantum import (
    measure as sender,
)

HERE = Path(__file__).resolve().parent
CONTACT = (1557806904, 1557806884)
LOADER = [1557806150, 1557806857, 1557806859, 1557806856, CONTACT[0]]
PARK = [CONTACT[1], 1557806168]
# Two outer-face electrodes, a seam shared by faces one and two, and a middle-face seam.
TAPS = [
    (1557806886, 1557806887),
    (1557806150, 1557806151),
    (1557806148, 1557806856),
    (1557806168, 1557806192),
]
EXPOSURES = 6
DRIVE = 0.75
QUANTUM = 2.0**-20


@cache
def calibrated_room():
    room, _, _, _ = sender.setup()
    # Register a positive displacement by its electric reading on the first face.
    # LAPACK may otherwise choose the opposite real eigenvector on a different host.
    room.V *= np.sign(room.V[0])
    return room


def native(checkout, chart):
    conf = dict(
        edges=chart.edges,
        faces=chart.faces,
        stocks=list(chart.initial.items()),
        gradient=[[x.numerator, x.denominator] for x in chart.gradient],
        birth=chart.source,
        route=LOADER,
        park=PARK,
        contact=CONTACT,
    )
    run = subprocess.run(
        ["node", str(HERE / "optical-contact.mjs"), checkout],
        input=json.dumps(conf),
        text=True,
        check=True,
        capture_output=True,
    )
    return json.loads(run.stdout)


def moments(room, start, kick, detuning, booking):
    """Keep every home/away history with its Weyl phase. No number truncation or sampler."""
    z = start[None, :]
    weights = np.ones(1, dtype=complex)
    word = np.zeros(1, dtype=int)
    for _ in range(EXPOSURES):
        if booking == "live":
            shifts = (1 - 2 * word[:, None]) * kick
            phases = np.exp(1j * np.einsum("ij,ij->i", z.conj(), shifts).imag)
            # One dwell of action pi/4 on the odd exchange projector at every comparison.
            weights = np.r_[
                np.cos(np.pi / 8) * weights, 1j * np.sin(np.pi / 8) * weights * phases
            ]
            z = np.concatenate((z, z + shifts))
            word = np.r_[word, 1 - word]
        elif booking == "empty":
            # The same exchange gate acts on |vacancy,vacancy> with S=I.
            # Its two coherent terms have the same material word and field.
            # In our common-phase convention they sum to exp(i pi/8).
            assert not np.any(kick) and detuning == 0
            weights *= np.cos(np.pi / 8) + 1j * np.sin(np.pi / 8)
        elif booking != "closed":
            raise ValueError(f"Unknown contact booking {booking}")
        z = z * room.phase
        weights *= np.exp(-1j * word * detuning)
    pairs = z.conj() @ z.T
    norm = np.diag(pairs).real
    gram = np.exp(pairs - norm[:, None] / 2 - norm[None, :] / 2)
    kernel = (
        weights.conj()[:, None]
        * weights[None, :]
        * gram
        * (word[:, None] == word[None, :])
    )
    np.testing.assert_allclose(kernel.sum(), 1, atol=2e-13, rtol=0)
    conditional = []
    for selected in [0, 1]:
        partial = kernel * (word[None, :] == selected)
        first = partial.sum(axis=0) @ z
        anom = np.einsum("r,ri,rj->ij", partial.sum(axis=0), z, z)
        occupation = z.conj().T @ partial @ z
        conditional.append((partial.sum().real, first, anom, occupation))
    return conditional


def read_spectra(room, chart, conditional, longitudinal):
    """Terminal broad-band electric mean and mean-square on separately held clocked copies."""
    w = -np.angle(room.phase)
    t = np.arange(1024)
    rot = room.phase[None, :] ** t[:, None]
    diffs = [w[j] - w[i] for i in range(3) for j in range(i + 1, 3)]
    sums = [w[j] + w[i] for i in range(3) for j in range(i, 3)]
    f = np.array(diffs + sums)
    t2 = np.c_[np.ones(len(t)), np.cos(np.outer(t, f)), np.sin(np.outer(t, f))]
    t1 = np.c_[np.ones(len(t)), rot.real, rot.imag]
    rows = []
    offsets = []
    rounded_offsets = []
    firsts = []
    records = []
    dc_inverse = np.linalg.pinv(t2[:512])[0]
    first = conditional[0][1] + conditional[1][1]
    occupation = conditional[0][3] + conditional[1][3]
    for u, v in TAPS:
        e = chart.edges.index(tuple(sorted((u, v))))
        orientation = 1 if u < v else -1
        c = orientation * (room.C[e] @ room.V) * np.sqrt(sender.KAPPA / (2 * room.nu))
        c_rot = rot * c
        mean = np.zeros(len(t))
        second = np.zeros(len(t))
        meter = []
        for word, (p, z, aa, number) in enumerate(conditional):
            g = orientation * longitudinal[word][e]
            wr = 2 * (c_rot @ z).real
            wr2 = (
                p * (c @ c)
                + 2 * np.einsum("ti,ij,tj->t", c_rot, aa, c_rot).real
                + 2 * np.einsum("ti,ij,tj->t", c_rot.conj(), number, c_rot).real
            )
            # Joint raw electric readings for the terminal appointment and the
            # home/away flag. Both words survive, including a zero-probability one.
            raw_e = p * g + wr
            raw_e2 = p * g * g + 2 * g * wr + wr2
            mean += raw_e - p * g
            second += raw_e2 - 2 * g * raw_e + p * g * g
            meter.append(
                dict(
                    word=word,
                    probability=float(p),
                    longitudinal_thirds=float(g),
                    raw_flux_joint_at_release=float(raw_e[0]),
                    raw_flux_squared_joint_at_release=float(raw_e2[0]),
                )
            )
        p1 = np.linalg.lstsq(t1[:512], mean[:512], rcond=None)[0]
        p2 = np.linalg.lstsq(t2[:512], second[:512], rcond=None)[0]
        np.testing.assert_allclose(t1[512:] @ p1, mean[512:], atol=3e-13, rtol=0)
        # The longest-wait squared-field reconstruction accumulates phase rounding.
        # Its absolute regression tolerance is about 1/100,000 of one display step.
        np.testing.assert_allclose(t2[512:] @ p2, second[512:], atol=1e-11, rtol=0)
        # A tap can recover all first moments only when it couples to every mode.
        if np.min(np.abs(c)) > 1.0e-7:
            firsts.append((p1[1:4] - 1j * p1[4:7]) / (2 * c))
        offsets.append(p2[0] - c @ c)
        scaled = second[:512] / QUANTUM
        # Near a half-bin, consistently use the lower integer; charge the small tie
        # window to the interval. This avoids machine-dependent nearest-even choices.
        quantized = np.floor(scaled + 0.5 - 0.001).astype("<i8")
        rounded_offsets.append(dc_inverse @ (quantized * QUANTUM) - c @ c)
        rows.append(2 * c**2)
        records.append(
            dict(
                edge=[u, v],
                first_4_flux_means=mean[:4].tolist(),
                raw_joint_at_release=meter,
                first_4_second_moment_codes=quantized[:4].tolist(),
                all_512_codes_sha256=sha256(quantized.tobytes()).hexdigest(),
                fitted_dc=float(p2[0]),
            )
        )
    assert len(firsts) >= 2
    for recovered in firsts:
        np.testing.assert_allclose(recovered, first, atol=2e-13, rtol=0)
    rows, offsets = np.array(rows), np.array(offsets)
    n = np.linalg.solve(rows[[0, 2, 3]], offsets[[0, 2, 3]])
    np.testing.assert_allclose(
        n, np.linalg.solve(rows[[1, 2, 3]], offsets[[1, 2, 3]]), atol=3e-13, rtol=0
    )
    np.testing.assert_allclose(n, np.diag(occupation).real, atol=3e-13, rtol=0)
    widths = []
    rounded = []
    for selected in ([0, 2, 3], [1, 2, 3]):
        inv = np.linalg.inv(rows[selected])
        widths.append(
            np.sum(abs(inv), axis=1) * sum(abs(dc_inverse)) * QUANTUM * 0.501 + 1.0e-12
        )
        rounded.append(inv @ np.array(rounded_offsets)[selected])
        assert np.all(abs(rounded[-1] - n) <= widths[-1])
    return n, records, np.array(rounded), np.array(widths)


def acquire(checkout):
    room = calibrated_room()
    chart = sender.load_chart()
    source = native(checkout, chart)
    inv = np.linalg.solve(room.K, room.C.T)
    long = np.eye(len(chart.edges)) - room.C @ inv
    trials = {}
    for key in ["live", "empty", "closed"]:
        sharp = source["empty" if key == "empty" else "charged"]
        flux, jump = (
            np.array([float(Fraction(x)) for x in sharp[k]])
            for k in ("before", "after")
        )
        jump -= flux
        background = room.coords(inv @ flux, np.zeros(3))
        kick = room.coords(inv @ jump, np.zeros(3))
        delta = (
            sender.H
            / (2 * sender.KAPPA)
            * (2 * (long @ flux) @ (long @ jump) + (long @ jump) @ (long @ jump))
        )
        for mode in [0, 2]:
            bank = []
            for polarity in [0, 1, -1]:
                start = background.copy()
                start[mode] += DRIVE * polarity
                conditional = moments(room, start, kick, delta, key)
                n, records, display, radii = read_spectra(
                    room, chart, conditional, [long @ flux, long @ (flux + jump)]
                )
                bank.append(
                    dict(
                        polarity=polarity,
                        modal_counts=n.tolist(),
                        away=conditional[1][0],
                        rounded_display=display.tolist(),
                        endpoint_records=records,
                    )
                )
            # Averaging opposite drives subtracts every response odd in drive
            # amplitude. Each reading includes both endpoint words.
            n0, nplus, nminus = [np.array(v["modal_counts"]) for v in bank]
            modes = (nplus + nminus) / 2 - n0
            r0, rplus, rminus = [np.array(v["rounded_display"]) for v in bank]
            measured = (rplus + rminus) / 2 - r0
            if key != "live":
                np.testing.assert_allclose(
                    modes, np.eye(3)[mode] * DRIVE**2, atol=3e-13, rtol=0
                )
            trials[f"{key}/{mode}"] = dict(
                optical_excess=modes.tolist(),
                signed_drives=bank,
                finite_resolution_lo=(measured - 2 * radii).tolist(),
                finite_resolution_hi=(measured + 2 * radii).tolist(),
                blank_subtracted_away=(bank[1]["away"] + bank[2]["away"]) / 2
                - bank[0]["away"],
            )
    return dict(
        run="level202-r7904",
        manifest_sha256="c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
        native=source,
        source_route=LOADER,
        vacant_control_extension=PARK,
        contact=CONTACT,
        readout_seams=TAPS,
        active_field_steps=EXPOSURES,
        frequencies=(-np.angle(room.phase)).tolist(),
        intensity_input=DRIVE**2,
        second_moment_quantum=QUANTUM,
        trials=trials,
    )


def verify(actual, expected):
    if isinstance(actual, dict):
        assert actual.keys() == expected.keys()
        for key in actual:
            verify(actual[key], expected[key])
    elif isinstance(actual, (list, tuple)):
        for left, right in zip(actual, expected, strict=True):
            verify(left, right)
    elif isinstance(actual, float):
        np.testing.assert_allclose(actual, expected, atol=2.0e-11, rtol=0)
    else:
        assert actual == expected


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider")
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--write", action="store_true")
    action.add_argument("--verify", action="store_true")
    parser.add_argument("--output", type=Path, default=HERE / "charged-scattering.json")
    options = parser.parse_args()
    result = acquire(options.collider)
    if options.verify:
        verify(result, json.loads(options.output.read_text()))
    else:
        options.output.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    print(
        json.dumps(
            {
                k: [v["optical_excess"], v["blank_subtracted_away"]]
                for k, v in result["trials"].items()
            }
        )
    )
