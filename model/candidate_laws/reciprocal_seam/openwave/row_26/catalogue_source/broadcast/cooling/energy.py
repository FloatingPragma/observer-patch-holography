"""Four controlled circulations on the two confined catalogue modes."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from flint import acb, arb, ctx

from .. import read as send
from .....row_27.catalogue_link.broadcast import read as link

HERE = Path(__file__).resolve().parent
TIMES = {7: (7, 12), 6: (15, 28)}
SCALE = 10**21


def record(x):
    """A centre with absolute error < 10^-21, certified before printing."""
    y = (x * SCALE + arb(1) / 2).floor().unique_fmpz()
    assert y is not None and abs(x * SCALE - y) < 1
    sign = "-" if y < 0 else ""
    w, f = divmod(abs(int(y)), SCALE)
    return f"{sign}{w}.{f:021}"


def trial(omega, u, c, t, energy, price):
    # D(a X), then D(b Y).  |a|²=|b|²=u, b/a=c+it.
    mu = energy / omega
    r = (u * mu).sqrt()

    def chi(d):
        return (-2 * u * d).exp() * (4 * r * d.sqrt()).bessel_j(0)

    g = (
        2
        * omega
        * (u - t * (-2 * u).exp() * (u * (4 * r).bessel_j(0) + r * (4 * r).bessel_j(1)))
    )
    z = (chi(2 + 2 * c) + chi(2 - 2 * c)) / 2 + (4 * u * t).sin() * chi(arb(1))
    p = (1 - z) / 2
    assert 0 < p < 1
    return dict(
        flip=p, confined_gain=g, common_gain=price * p, total_gain=g + price * p
    )


def filter_parameters(lam, n, k):
    omega = (lam * (1 - arb(lam) / 36)).sqrt()
    z = acb(1 - arb(lam) / 18, omega / 3)
    u = lam * abs(1 - z**n) ** 2 / (18 * omega)
    ratio = -(z**k)
    return omega, u, ratio.real, ratio.imag


def optics(d, p0, dp):
    # The common pulse has one third of the original electric amplitude.
    s = arb(d["source_response"]) / 3
    ell = arb(d["pilot_response"])
    loss = 2 * (s / 12).sin() ** 2
    h = arb(1) / 3
    a, b = d["receivers"]
    assert Q(a["real"]) == Q(b["real"]) and Q(a["imag_over_sqrt3"]) == -Q(
        b["imag_over_sqrt3"]
    )
    bearing = acb(arb(a["real"]), arb(3).sqrt() * arb(a["imag_over_sqrt3"]))
    points = []
    for point in d["spectral"]["visibility_trillionths"]:
        v = arb(point) / 10**12
        x = v * (1 - p0 * loss)
        dx = -v * dp * loss
        phase = (h.tan() * dx / (1 + h.tan() ** 2 * x * (x + dx))).atan()
        dj = 3 * h.cos() * (ell / 6).sin() * dx / 2
        w = dj * bearing
        delay = 2 * (w / (1 + w)).real
        assert phase < 0 < delay
        points.append(
            dict(
                visibility=record(v),
                phase=record(phase),
                delay=record(delay),
                turn_first=record((1 + w).arg()),
            )
        )
    return dict(
        meter=d["meter"],
        pilot=d["pilot"],
        receivers=[a["owner"], b["owner"]],
        magnetic=str(Q(d["source_response"]) / 3),
        hand_over_visibility=record(-dp * loss),
        endpoints=points,
    )


def compare(row, trace):
    assert row["face"] == trace["faces"] and row["formed"] == trace["formed"]
    assert row["energy"] == trace["initial_energy"]
    lam = 1 / (Q(row["energy"]) * 8)
    assert lam.denominator == 1
    lam = int(lam)
    n, k = TIMES[lam]
    omega, u, c, t = filter_parameters(lam, n, k)
    h = arb(row["energy"])
    price = arb(row["work"]) / 9
    assert Q(row["work"]) / 9 == Q(12 - lam, 18)
    blank = trial(omega, u, c, t, arb(0), price)
    occupied = trial(omega, u, c, t, h, price)
    reverse = trial(omega, u, c, -t, h, price)
    gap = occupied["flip"] - blank["flip"]
    assert 0 < blank["total_gain"] < -occupied["total_gain"] < h
    assert 0 < occupied["common_gain"] < -occupied["confined_gain"] < h
    assert reverse["total_gain"] > 0 and gap > 0
    beta = Q(row["response"]) / 3
    # Bernstein for a binary indicator, both arms counted separately.
    nshots = 2**29
    tol = gap / 4
    failure = 4 * (-nshots * tol**2 / (2 * (occupied["flip"] + tol / 3))).exp()
    assert failure < arb("1e-6")

    def readings(d):
        return {key: record(x) for key, x in d.items()}

    return dict(
        faces=row["face"],
        owners=row["formed"],
        lam=lam,
        energy=row["energy"],
        first_pair=[0, n],
        second_pair=[k, k + n],
        omega=record(omega),
        u=record(u),
        sine=record(t),
        work=str(Q(row["work"]) / 9),
        blank=readings(blank),
        occupied=readings(occupied),
        reverse=readings(reverse),
        flip_change=record(gap),
        copies_per_arm=nshots,
        receiver=row["receiver"],
        electric=str(beta),
        outside_square_change=record(arb(str(beta**2)) * gap),
        pilot_comparison=optics(trace, blank["flip"], gap),
    )


def run(full=False):
    raw = (send.HERE / "readings.json").read_bytes()
    old = json.loads(raw)
    light = (link.HERE / "readings.json").read_bytes()
    survey = json.loads(light)
    assert survey["parent_sha256"] == sha256(raw).hexdigest()
    assert old["manifest_sha256"] == survey["manifest_sha256"] == send.m.PIN
    if full:
        assert send.m.matches(link.HERE / "readings.json", link.run(True))
    with ctx.workprec(192):
        cases = [
            compare(a, b) for a, b in zip(old["cases"], survey["cases"], strict=True)
        ]
    return dict(
        release=send.m.RELEASE,
        run=send.m.RUN,
        manifest_sha256=send.m.PIN,
        source_sha256=sha256(raw).hexdigest(),
        light_sha256=sha256(light).hexdigest(),
        cases=cases,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Keep replay checks enabled")
    data = run(args.full)
    if args.verify:
        assert send.m.matches(HERE / "readings.json", data)
        print("Verified two four-kick comparisons and the exterior predictions.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
