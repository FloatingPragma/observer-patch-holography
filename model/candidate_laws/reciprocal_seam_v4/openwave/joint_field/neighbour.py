"""One fixed contact. Contrast a neighbouring circulation with its opposite."""

from fractions import Fraction
import json

import numpy as np

from . import first, sphere_field as sf, sphere_input
from .vacuum import CHI, G, H, J


def pulse(chart, link):
    """First disjoint six-link circuit that couples at order K."""
    seam = chart.index[link]
    for f, rim in enumerate(chart.curl):
        if len(rim) != 6 or any(set(link) & set(chart.seams[i]) for i in rim):
            continue
        delta = [rim.get(i, 0) for i in range(len(chart.seams))]
        assert not any(chart.divergence(delta).values())
        coefficient = sum(
            Fraction(col.get(seam, 0) * sum(delta[i] * x for i, x in col.items()), 9)
            / chart.areas[q]
            for q, col in enumerate(chart.curl)
        )
        if coefficient:
            return f, np.array(delta), coefficient
    raise ValueError("no such neighbour")


def cost(e, p, b):
    """Q on means in electric thirds, with p the area-normalized flux."""
    return CHI * (e @ e + p @ p - e @ (b @ p))


def trial(b, s, e, shift, tilt, initial, end, dwell):
    """Fields at both stops. The pulse changes no incident active electric."""
    active = np.eye(1, len(e), s)[0]
    E = e + shift
    p = tilt * (b.T @ shift)
    x = E + J * active * initial
    y = E + J * active * end
    q = p - b.T @ (E + J * active * dwell)
    after = y + b @ q
    # Differences of the quadratic within a common word launch. The covariance
    # cancels between shifted copies, not between the initial and final stops.
    return np.array([cost(x, p, b), cost(after, q, b), x[s], after[s]])


def response(b, s, e, drive, tilt, initial, end, dwell):
    pair = np.array(
        [trial(b, s, e, u * drive, tilt, initial, end, dwell) for u in (-1, 1)]
    )
    before, after, left, right = (pair[1] - pair[0]) / 2
    assert abs(left) < 1e-13
    return dict(
        tilt=tilt,
        initial_odd=float(before),
        terminal_odd=float(after),
        work_odd=float(after - before),
        terminal_link_odd=float(right),
    )


def modal_prices(geom, sim, e, drive, central):
    # Independent full quadratic at both stops, on both displaced launches.
    # The drive is invisible in the first interaction picture contact. Rotate
    # its displacement freely in every active mode and retain the full noise.
    a = geom["active_index"]
    k = geom["eigenvalues"]
    nu = geom["omega"]
    x0 = (
        geom["axes"].T
        @ ((geom["curl"].T @ drive) / np.sqrt(geom["area"]))
        / (k * np.sqrt(sf.KAPPA))
    )
    static = CHI * (J**2 * central[a] + 2 * e[a] * J)
    prices = []
    for t in (0, 1):
        transform = geom["transform"][t]
        x, p = np.split(sim["mean"][t] @ transform.T, 2, axis=1)
        dx, dp = np.split(
            np.einsum(
                "ij,ajk,ik->ai",
                transform,
                sim["cov_change"][t],
                transform,
                optimize=True,
            ),
            2,
            axis=1,
        )
        common = static * sim["mean"][t, :, -1] + G * (1 - sim["exchange"][t])
        common[sf.ARMS.index("parked")] -= G  # contact off
        tilts = []
        for tilt in (0.0, 0.5, 1.0):
            p0 = (tilt - 0.5) * H * k * x0
            sx, sp = x0, p0
            if t:
                co = 1 - H**2 * k / 2
                sx, sp = co * x0 + H * p0, co * p0 - H * nu**2 * x0
            tilts.append(
                [
                    common
                    + H
                    / 2
                    * ((dx + (x + r * sx) ** 2) * nu**2 + dp + (p + r * sp) ** 2).sum(
                        axis=1
                    )
                    for r in (-1, 1)
                ]
            )
        prices.append(tilts)
    return np.array(prices)


def electric_export(geom, wave, e, drive, cap=6):
    # Independent oscillator evolution. Keep only electric means sufficient to
    # compare two coasting controls with the released copy, in integer 1e-10.
    a = geom["active_index"]
    c = geom["curl"]
    ca = c / np.sqrt(geom["area"])
    B = H * ca
    u = geom["axes"]
    k = geom["eigenvalues"]
    active = geom["active_sample"]
    from_field = ca @ u
    central = np.eye(1, len(e), a)[0] - from_field @ (active / k)
    sim = sf.evolve(wave, e[a], cap)
    terms = B @ B[a]
    indices = np.flatnonzero(terms)
    readings = []
    for arm in range(len(sf.ARMS)):
        stops = []
        for t in (0, 1):
            row = sim["mean"][t, arm]
            x, p = np.split(geom["transform"][t] @ row, 2)
            field = e + J * central * row[-1] + np.sqrt(sf.KAPPA) * (from_field @ x)
            flux = np.sqrt(sf.KAPPA) * (u @ (p + H * k * x / 2))
            coast = field[a] + B[a] @ (flux - B.T @ field)
            stops.append(np.r_[field[indices], coast])
        readings.append(stops)
    return dict(
        cutoff=cap,
        displaced_prices=np.rint(1e10 * modal_prices(geom, sim, e, drive, central))
        .astype(int)
        .tolist(),
        seams=indices.tolist(),
        weight=terms[indices].tolist(),
        last_column="same link after a free field count",
        unit=1e-10,
        stops=np.rint(np.array(readings) * 1e10).astype(int).tolist(),
    )


def infer(data, seam):
    # Reconstruct the pre-shear link and the integrated contact response
    # independently of the probabilities and two-word matrix exponential.
    i = data["seams"].index(seam)
    stops = data["unit"] * np.array(data["stops"])
    x, y = stops[:, 0], stops[:, 1]
    row = np.array(data["weight"])
    raw = 2 * y[:, i] - y[:, :-1] @ row - y[:, -1]
    moved = (raw - x[:, i]) / J
    integrated = -(y[:, i] - raw - x[:, -1] + x[:, i]) / (J * row[i])
    return np.stack((moved, integrated), axis=1)


def study(mounted=False):
    chart, link, e, src = sphere_input.build(mounted)
    s = chart.index[link]
    geom, wave = sf.coordinates(chart, s)
    b = H * geom["curl"] / np.sqrt(geom["area"])
    assert abs(H - 1 / 3) < 1e-14
    f, drive, gain = pulse(chart, link)
    assert drive[s] == 0 and abs(b[s] @ (b.T @ drive) - float(gain)) < 1e-14
    var = float(np.linalg.norm(wave[0]) ** 2)
    coeff = -CHI * J * float(gain)
    arms = []
    for name in sf.ARMS:
        if name in ("mixed", "parked"):
            initial = 0.5
            delta = avg = 0.0
        else:
            initial = float(
                abs(first.ARMS[name][1]) ** 2 / np.linalg.norm(first.ARMS[name]) ** 2
            )
            delta, avg = first.compare(e[s], var, name)
        end = initial + delta
        dwell = initial + avg
        settings = [
            response(b, s, e, drive, t, initial, end, dwell) for t in (0.0, 0.5, 1.0)
        ]
        for record in settings:
            t = record["tilt"]
            pred = coeff * ((1 - t) * delta + (2 * t - 1) * avg)
            assert abs(record["work_odd"] - pred) < 1e-12
        arms.append(
            dict(
                name=str(name),
                initial=initial,
                terminal=float(end),
                integrated=float(dwell),
                settings=settings,
            )
        )
    electric = electric_export(geom, wave, e, drive)
    np.testing.assert_allclose(
        infer(electric, s),
        [[a["terminal"] - a["initial"], a["integrated"] - a["initial"]] for a in arms],
        atol=2e-9,
        rtol=0,
    )
    return dict(
        electric=electric,
        source=src,
        drive_face=f,
        loop=[[*chart.seams[i], int(drive[i])] for i in np.flatnonzero(drive)],
        coefficient=str(gain),
        variance=var,
        half_per_transfer=coeff / 2,
        arms=arms,
        exchange_norm=2 * G,
    )


if __name__ == "__main__":
    import sys

    print(json.dumps(study("--mounted" in sys.argv), indent=2, allow_nan=False))
