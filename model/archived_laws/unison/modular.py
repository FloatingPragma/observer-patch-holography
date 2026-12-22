"""One version per completed pass. Test a private phase against actual readings."""

from pathlib import Path
import json
import numpy as np
from . import reader
from ..chime import conditioning


def audit(level=3):
    log, raw = reader.read(level)
    data, receipt = reader.deliver(log, raw, 0)
    flux = reader.verify(log, data)[0]
    k, V, B = conditioning.modes(log)
    U = (B @ V) / np.sqrt(k)
    s = 1 / (3 * (1 + level))
    y = 0.5 * (data["lo"] + data["hi"]) @ U / np.sqrt(k)
    z = data["close"] @ U / np.sqrt(k)
    p = data["rate"] @ V
    # Three disjoint tasks: fit gain on k>=6, read the hand near k=2,
    # estimate the opening population on the remaining modes.
    high = k >= 6
    h = float(
        np.mean((z - y)[:, high] * p[:, high]) / (np.mean(p[:, high] ** 2) - 0.5 / s)
    )

    def shell(a):
        return abs(k - a) < 1e-8

    a = min([v for v in k if shell(v).sum() >= 2], key=lambda v: abs(v - 2))
    panel = shell(a)
    vinit = (k >= 1) & (k < 6) & ~panel
    readings = y[0, vinit] ** 2 - 1 / (s * k[vinit])
    initial = float(readings.mean())
    omega = float(np.sqrt(a * (1 - h * h * a / 4)))
    theta = float(2 * np.arcsin(h * np.sqrt(a) / 2))
    # Passive recombination of two projected modes is fixed by local corner order.
    sub = V[:, panel]
    i = sub[0] / np.linalg.norm(sub[0])
    other = sub[1] - (sub[1] @ i) * i
    if np.linalg.norm(other) < 1e-10:
        raise ValueError("degenerate address choice")
    j = other / np.linalg.norm(other)
    Q = z[:, panel] * np.sqrt(omega)
    P = (p[:, panel] - h * a * z[:, panel] / 2) / np.sqrt(omega)
    hand = (Q + 1j * P) @ (i - 1j * j) / np.sqrt(2)

    def phase(series, r):
        return float(-np.angle(np.vdot(series[:-r], series[r:])))

    def wrap(angle):
        return float(np.angle(np.exp(1j * angle)))

    def line(v):
        return np.fft.fftfreq(len(v))[np.argmax(abs(np.fft.fft(v)))] * (-2 * np.pi)

    first = float(line(hand))

    # Modular speed for the circular subsystem on the opening reference.
    def beta(v):
        nu = v * (omega + 1 / omega) / 2
        return float(np.log((nu + 0.5) / (nu - 0.5))) if nu > 0.5 else None

    unit = beta(1.5)
    residual = []
    for r in [1, 3, 7, 11]:
        if len(hand) <= r:
            continue
        measured = phase(hand, r)
        residual.append(
            dict(
                lag=r,
                measured=measured,
                prediction=wrap(theta * r),
                error=wrap(measured - theta * r),
                parked_error=measured,
            )
        )
    # Test equivalence on the uncompressed opening algebra. For a single
    # modular increment every canonical plane would rotate through one angle.
    peak = (
        np.fft.rfftfreq(len(z))[np.abs(np.fft.rfft(z, axis=0)).argmax(axis=0)]
        * 2
        * np.pi
    )
    expected = 2 * np.arcsin(h * np.sqrt(k) / 2)

    def rms(a):
        return float(np.sqrt(np.mean(a * a)))

    # Full measured channel changes covariance even on a single clock plane.
    # Equal normalized oscillators rotate, while the three measured strokes heat.
    recoil_first = s * a / 4
    extra_x = h * h * recoil_first + s / 2
    extra_p = (
        (1 - h * h * a / 2) ** 2 * recoil_first
        + (h * a / 2) ** 2 * s / 2
        + recoil_first
    )
    return dict(
        observer=receipt,
        versions=len(y),
        last_load_appointment=3 * len(y),
        level=level,
        modes=len(k),
        clock_eigenvalue=float(a),
        multiplicity=int(panel.sum()),
        h=h,
        estimated_input_variance=initial,
        variance_estimate_se=float(readings.std(ddof=1) / np.sqrt(len(readings))),
        prior_modular_speed=unit,
        empirical_modular_speed=beta(initial),
        modular_increment=theta / unit,
        fitted_hand_radians=theta,
        measured_hand_peak=float(first),
        bin_width=float(2 * np.pi / len(y)),
        phase_comparisons=residual,
        added_clock_variance=float((omega * extra_x + extra_p / omega) / 2),
        common_rotation_rms=rms(peak - peak.mean()),
        dispersive_peak_rms=rms(peak - expected),
        nonzero_transfers=int(np.sum(flux != 0)),
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    output = audit()
    print(output)
    if parser.parse_args().write:
        (Path(__file__).parent / "modular.json").write_text(
            json.dumps(output, indent=2, allow_nan=False) + "\n"
        )
