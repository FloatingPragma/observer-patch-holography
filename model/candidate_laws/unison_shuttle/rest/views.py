"""Examples with identical flux readouts. No extra signal is added to the archive."""

import json
import numpy as np
from scipy.stats import chi2
from ...unison_loom import balance
from . import one, current, distance, read

CHANGES = (-0.5, 0.0, 0.5, 1.0)


def echo(d, slope, a):
    return 2 * d * a if slope == 0 else a * np.expm1(2 * d * slope) / slope


def view(row, x, change):
    tracks = row["tracks"]
    i, j = row["i"], row["j"]
    steps = np.array(tracks["layers"])
    d = np.linalg.norm(x, axis=1)
    far = int(d.argmax())
    rate = change / (j - i)

    def scale(t):
        return 1 + rate * (t - i)

    grid = np.arange(i, j + 1)
    # Apertures and sources have comoving radii. A change of spatial scale
    # multiplies physical area and dilutes normal E by inverse factors.
    radius = row["radius"]
    area = 4 * np.pi * (0.02 * radius * scale(grid)) ** 2
    # For departure to arrival allow the largest scale in each whole write.
    # Each touched hand receives at least one crossing, then a read and reset.
    paths = [{(t, b): h for t, b, h in tracks[k]["arrivals"]} for k in current.SIGNS]
    loc = [tracks[k]["cuts"][0] for k in current.SIGNS]
    norm2 = peak = 0.0
    moves = readouts = 0
    for t, n in enumerate(steps.tolist(), i + 1):
        loss = np.zeros(len(x))
        for b in range(1, n + 1):
            for m, route in enumerate(paths):
                if (t, b) not in route:
                    continue
                u = loc[m]
                v = route[t, b]
                speed = np.linalg.norm(x[v] - x[u]) * n * max(scale(t - 1), scale(t))
                if speed >= 1:
                    raise ValueError("superluminal carrier")
                gap = speed**2 / (n * (1 + np.sqrt(1 - speed**2)))
                loss[u], loss[v] = loss[v] + gap, loss[u] + gap
                loc[m] = v
                peak = max(speed, peak)
                moves += 1
        norm2 += loss @ loss
        readouts += np.count_nonzero(loss)
    assert readouts == tracks["moved_hands"] and moves == row["moves"]
    Hdot = -((rate / scale(grid)) ** 2)
    floor = row["aperture"]["floor"]
    upper = float(area.max())
    return dict(
        change=change,
        volume_factor=scale(j) ** 3,
        peak_bound=peak,
        sign_tv_bound=0.70 * np.sqrt(norm2),
        max_area=upper,
        mean_negative_Hdot=-Hdot.mean(),
        # Necessary condition only, in the illustrative units.
        coupling_times_flux_unit_squared_ceiling=-Hdot.mean() * 240 * upper**2 / floor,
        far_home=far,
        far_comoving=d[far],
        hypothetical_echo=[echo(d[far], rate, scale(t)) for t in (i + 1, j - 1)],
    )


def flux_measurement(info, tape, row, x):
    # Read which signed bodies fall inside each aperture in the proposed chart.
    # No metric scale enters this inclusion because body and aperture comove.
    charge = 0
    for sign, name in zip((1, -1), current.SIGNS, strict=True):
        delta = np.asarray(row["positions"][name])[:, None] - x[None]
        r = np.linalg.norm(delta, axis=2) / row["radius"]
        assert np.all((r < 0.015) | (r > 0.025))
        charge = charge + sign * (r < 0.02)
    D = balance.design(info)[0]
    sl = slice(row["i"], row["j"] + 1)
    meter = (tape["lo"][sl] + tape["hi"][sl]) / 2
    observed = meter @ D.T
    expected = charge - (np.asarray(info["initial_loads"]) - 1)
    residual = observed - expected
    L = np.linalg.cholesky(3 * D[1:] @ D[1:].T)
    z = np.linalg.solve(L, residual[:, 1:].T)
    square = np.sum(z * z)
    tail = 2 * min(chi2.sf(square, z.size), chi2.cdf(square, z.size))
    np.testing.assert_allclose(tail, row["residual_tail"], atol=1e-9)
    return dict(dof=z.size, square=square, tail=tail)


def run():
    info, tape, _, seal = one.load(one.KEY, 0)
    row = one.decode(info, tape, 0)
    homes, _ = distance.directions(info["faces"])
    x = (homes - homes[0]) * row["radius"]
    assert np.linalg.norm(x[0]) == 0
    for k in current.SIGNS:
        np.testing.assert_allclose(x[row["tracks"][k]["cuts"]], row["positions"][k])
    return dict(
        seal=seal,
        first=row["i"],
        last=row["j"],
        common_flux=flux_measurement(info, tape, row, x),
        views=[view(row, x, c) for c in CHANGES],
    )


if __name__ == "__main__":
    result = run()
    (read.HERE / "views.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    print(result["views"])
