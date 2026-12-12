"""Compare neutral releases selected by a field record at home and at the probe."""

import argparse
import json
from math import sqrt

import numpy as np
from scipy.linalg import hadamard

from ...row_26.free_attraction.dipole import measure
from .star_response import HERE, RATE, chart, places, require, rounded, voltages


def stations(g, mask, sources, probes, arms, points):
    """Take all parallel ten-owner translations fitting the signed source chart."""
    occupied = {i for k in sources for i in [k, *g[k]]}
    result = {}
    for x, first in zip(probes, arms, strict=True):
        tree = chart.star(g, mask, x)
        if not tree or not set(tree) <= points.keys() or occupied.intersection(tree):
            continue
        s = 1 if points[x][0] % 3 == 0 else -1
        ordered = [x, *first]
        for tip in first:
            for direction in chart.E:
                wanted = tuple(np.subtract(points[tip], s * np.array(direction)))
                if wanted != points[x]:
                    ordered.append(
                        next(int(k) for k in g[tip] if points[int(k)] == wanted)
                    )
        require(
            len(ordered) == 10 and set(ordered) == set(tree), "Mismatched translation"
        )
        result[x] = s, list(map(int, ordered))
    return result


def response(line, M, density):
    """The susceptibility subtraction determined separately on each launch."""
    chi = np.einsum("nij,ijab->nab", density, line.chi)
    mobility = M.T @ chi @ M
    require(np.min(np.linalg.eigvalsh(mobility)) > 1e-6, "Unresolved position")
    A = mobility[:, :2, 2:] @ np.linalg.inv(mobility[:, 2:, 2:])
    e = np.linalg.eigvalsh(A)
    require(
        np.max(abs(A - A.transpose(0, 2, 1))) < 1e-8
        and e.min() > -1 / 12
        and e.max() < 1 / 4,
        "Calibration outside convex position",
    )
    B = np.concatenate([np.broadcast_to(np.eye(2), A.shape), -A], axis=2)
    require(np.max(abs(B @ mobility[:, :, 2:])) < 1e-10, "Uniform field not removed")
    return -B @ M.T @ chi[:, :, 10:], B


def launch(phi, coords, apparatus):
    """Resolve the two branches only at the home, before testing at another centre."""
    M = np.kron(np.eye(2), coords)
    line = apparatus["doublet"]
    work = np.einsum("ijk,nk->nij", line.gain, phi)
    energies, axes = np.linalg.eigh(work)
    selected = axes[:, :, 0]
    lower = selected[:, :, None] * selected[:, None, :]
    lower[energies[:, 1] - energies[:, 0] < 1e-12] = np.eye(2) / 2
    forward, B = response(line, M, lower)
    reverse, _ = response(line, M, np.eye(2) - lower)
    return (forward - reverse) / 2, (selected[0], B[0], forward[0])


def check_direct(apparatus, coords, held, phi):
    # Independently evaluate the unforced-subtracted second derivative
    # of the two calibrated position coordinates in the 840-dimensional line.
    vector, B, kernel = held
    wave = apparatus["doublet"].mode @ vector
    positions = apparatus["coordinates"] @ np.kron(np.eye(2), coords) @ B.T

    def second(V):
        def H(v):
            return apparatus["H"] @ v + V * v

        y = H(wave)
        return 2 * (y * y - wave * H(y)) @ positions

    direct = second(apparatus["charge"] @ phi) - second(0)
    require(np.max(abs(direct - kernel @ phi)) < 1e-10, "Release derivative differs")


def comparison(g, mask, sources, probes, arms, points, active=None):
    panel = stations(g, mask, sources, probes, arms, points)
    if active is not None:
        panel = {k: panel[k] for k in active}
    apparatus = measure.instrument(4, RATE)
    v = voltages(g, mask, sources, probes, arms, complete=True)
    words = hadamard(len(sources))[1:].astype(float)
    phi, kernel, held, coordinate = {}, {}, {}, {}
    for k, (s, tree) in panel.items():
        position = np.array([chart.xy(np.subtract(points[k], points[i])) for i in tree])
        require(
            all(
                abs(np.linalg.norm(position[a] - position[b]) - 1 / sqrt(3)) < 1e-10
                for a, b in chart.TREE
            ),
            "The ten-owner survey is not parallel",
        )
        phi[k] = 2 * RATE * (words @ (v[tree] - v[k]).T)
        kernel[k], held[k] = launch(phi[k], position, apparatus)
        coordinate[k] = position
    pairs = []
    for h, (s, _) in panel.items():
        for x, (t, _) in panel.items():
            if s != t or h == x:
                continue
            require(
                np.max(abs(coordinate[h] - coordinate[x])) < 1e-10, "Frame mismatch"
            )
            bearing = chart.xy(np.subtract(points[x], points[h]))
            r2 = round(float(bearing @ bearing))
            direction = bearing / sqrt(r2)
            transverse = np.array([-direction[1], direction[0]])
            check_direct(apparatus, coordinate[x], held[h], phi[x][0])

            def reading(anchor):
                return np.einsum("nkj,nj->k", kernel[anchor], phi[x]) / len(words)

            measured = reading(h)
            local = reading(x)
            pairs.append(
                [
                    h,
                    x,
                    r2,
                    float(direction @ measured),
                    float(transverse @ measured),
                    float(direction @ local),
                ]
            )
    rows = np.array(pairs)
    summary = []
    for lo, hi in ((1, 4), (4, 16), (16, 64), (64, 256)):
        selected = rows[(rows[:, 2] >= lo) & (rows[:, 2] < hi)]
        if not len(selected):
            continue
        x = np.sqrt(selected[:, 2])
        vals = selected[:, 3:]
        summary.append(
            dict(
                r_min=sqrt(lo),
                r_below=sqrt(hi),
                pairs=len(x),
                home_inward=int(sum(vals[:, 0] > 1e-10)),
                local_inward=int(sum(vals[:, 2] > 1e-10)),
                mean_r_times_home=float(x @ vals[:, 0] / len(x)),
                rms_r_times_transverse=float(np.sqrt(np.mean((x * vals[:, 1]) ** 2))),
                mean_r_times_local=float(x @ vals[:, 2] / len(x)),
            )
        )
    return dict(
        homes=list(panel),
        pairs=len(rows),
        summary=summary,
        first_pair=dict(
            home=pairs[0][0],
            detector=pairs[0][1],
            radius_squared=pairs[0][2],
            retained=pairs[0][3],
            transverse=pairs[0][4],
            local=pairs[0][5],
        ),
    )


def run():
    g, m, sources, probes, arms, _, _, points = places()
    current = comparison(g, m, sources, probes, arms, points)
    return rounded(
        dict(
            manifest=chart.manifest(),
            source="star-response.json",
            bank="all nonconstant Hadamard rows and their reversals",
            registered=current,
            full_matched=comparison(
                g,
                np.ones_like(m),
                sources,
                probes,
                arms,
                points,
                active=current["homes"],
            ),
            full=comparison(g, np.ones_like(m), sources, probes, arms, points),
        )
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the meter with assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if cli.parse_args().verify:
        require(
            data == (HERE / "release-response.json").read_text(),
            "Different release comparison",
        )
        print("Verified the home and local launch comparisons")
    else:
        print(data, end="")
