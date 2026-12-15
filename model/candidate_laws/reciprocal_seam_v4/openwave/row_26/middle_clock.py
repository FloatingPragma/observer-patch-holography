"""Two radial clock comparisons on the supplied compact-pulse geometry."""

from hashlib import sha256
import json
from math import atanh, sqrt
from pathlib import Path

from flint import arb, ctx
from scipy.integrate import quad

from . import shell_readout as source

OUT = Path(__file__).with_suffix(".json")
U, W, V = 1 / 4, 3 / 8, 1 / 2
BANDS = ((U, W), (W, V))
K = 10


def q(r):
    return sqrt(1 - r * r)


def c(r):
    return 1 / (r * (1 - r * r))


def weight(r):
    return 1 / ((1 - r * r) * (1 + K / c(r)))


def integral(f, band):
    return quad(f, *band, epsabs=2e-13, epsrel=2e-13)[0]


def crossing(a, b):
    """Blank timing and worst wait, using the stationary window of the pulse."""
    with ctx.workprec(128):
        left, right = arb(a), arb(b)
        t = right.atanh() - left.atanh()
        last = -arb(19) / 100 + 2 * t
        # The local clock wait is 10 r q^2 times the blank received interval.
        latest_count = -arb(19) / 100 + t + 10 * right * (1 - right**2) / 200
        assert last < arb(13) / 100 and latest_count < arb(13) / 100
        return dict(
            blank_half_time_over_qw=float(t),
            last_echo=float(last),
            latest_count=float(latest_count),
        )


def clock(band, m, n):
    duration = integral(lambda r: (c(r) * m(r) - n(r)) / (1 - r * r), band)
    tag = integral(lambda r: (weight(r) + 1 / (1 - r * r)) * n(r), band)
    return (duration + tag) / integral(weight, band)


def volume(band, m, n, density=lambda r: 1, drift=lambda r: 0):
    """Between arrivals plus the local wait. Normalize by the between-only blank."""

    def slope(r):
        wait = K / c(r)
        return r * r * density(r) * (n(r) + (1 + wait) * (c(r) * m(r) + drift(r)))

    return integral(slope, band) / integral(lambda r: r * r * density(r), band)


def report():
    raw = source.OUT.read_bytes()
    inputs = json.loads(raw)
    gain = c(W) + K
    receipts = []
    for band in BANDS:
        norm = integral(weight, band)
        t = atanh(band[1]) - atanh(band[0])
        receipts.append(
            dict(
                radii=band,
                **crossing(*band),
                norm=norm,
                tag_multiplier=1 + t / norm,
                echo_multiplier=t / norm,
            )
        )
    answers = []
    for row in inputs["predictions"]:
        energy = row["energy_from_stress"]
        answers.append(
            dict(
                width=row["width"],
                energy=energy,
                eta_times_required_response=gain * energy / 4,
                eta_times_held_log_spacing=[(c(W) - c(r)) * energy / 4 for r in (U, V)],
            )
        )

    def fixed(r):
        return 1.0

    def none(r):
        return 0.0

    def target(r):
        return c(W) - c(r)

    # Constant m=1, extra lapse slope with n(w)=0. Both local signs hold.
    def slow(r):
        return target(r) + r - W

    # At n=0, fixed geometry plus this density change fakes both count tests.
    def fake(r):
        return gain / (1 + K / c(r))

    # A spatially varying positive material response, also satisfying both signs.
    def growth(r):
        return 1 + r - W

    def stable(r):
        return c(W) - c(r) * growth(r)

    controls = {}
    for name, m, n, d in (
        ("unit", fixed, target, none),
        ("lapse_gradient", fixed, slow, none),
        ("varying_mass", growth, stable, none),
        ("density_only", none, none, fake),
    ):
        controls[name] = dict(
            clock=[clock(ab, m, n) for ab in BANDS],
            count=[volume(ab, m, n, lambda r: 1 + 2 * r, d) for ab in BANDS],
        )
    return dict(
        scope="Conditional geometry and synthetic controls. No physical v4 echo or four-volume.",
        source_sha256=sha256(raw).hexdigest(),
        middle=W,
        boost_speed="3/5",
        wait_coefficient=K,
        gain=gain,
        bands=receipts,
        conditional=answers,
        controls=controls,
        measured_clock=None,
        measured_count=None,
        calibrated_eta=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
