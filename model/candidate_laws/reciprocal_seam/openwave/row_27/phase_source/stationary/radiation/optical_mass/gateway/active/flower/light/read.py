"""Rates, hand readings, marker and the same signed flash through seven-face contacts."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.signal import fftconvolve

from ...mixed import beam as b
from .. import response as r

HERE = Path(__file__).resolve().parent
R, T, D = b.R, b.T, r.m.CHOICES
K, H, S, C = r.K, r.H, r.S, r.C
LEAD = r.END
V = r.visibility()
CASES = {
    "inverse": ((-1,), (-1,)),
    "forward_reader": ((-1,), (1,)),
    "same_draw_law": ((1, -2), (1, -2)),
}
WIDTH = b.WIDTH


def measure(g, sender, reader):
    """Fractional hand loss, pilot susceptibility. Includes gateway probabilities."""
    loss = np.zeros_like(g)
    chi = np.zeros_like(g)
    for j in reader:
        w = 4 * abs(j)
        dephasing = sum(
            -np.sign(i) * 2 * np.sin((4 * i * w / (2 * K)) * g) ** 2 for i in sender
        )
        factor = S * C * V ** (w * w) * dephasing / (D * len(reader) * len(sender))
        loss += factor * S / (D * H)
        chi += np.sign(j) * w * w * factor / (2 * K)
    return loss, chi


def taylor(sender, reader):
    """Coefficients of sum G^2 and absolute bounds multiplying (sum G^2)^2."""
    quad, rem = np.zeros(2), np.zeros(2)
    for i in sender:
        for j in reader:
            w = 4 * abs(j)
            phase = 4 * i * w / K
            gain = -np.sign(i) * S * C * V ** (w * w) / (D * len(reader) * len(sender))
            pair = gain * np.array([S / (D * H), np.sign(j) * w * w / (2 * K)])
            quad += 0.5 * phase**2 * pair
            rem += phase**4 / 24 * abs(pair)
    return quad, rem


def constants(sender, reader):
    m2 = np.mean([np.sign(i) * (4 * i) ** 2 for i in sender])
    j2 = np.mean([(4 * j) ** 2 * V ** ((4 * j) ** 2) for j in reader])
    j4 = np.mean([np.sign(j) * (4 * j) ** 4 * V ** ((4 * j) ** 2) for j in reader])
    hand = -C * S * S * m2 * j2 / (2 * H * D**2 * K**2)
    optical = -64 * C * S * m2 * j4 / (8 * H * D * K**3)
    sites, _, scores = r.observer()
    u = scores.T @ (sites @ r.m.a.gate.BASIS)
    np.testing.assert_allclose(
        taylor(sender, reader)[0], [hand, 2 * H * optical / 64], rtol=1e-13, atol=0
    )
    a = r.axis()["both"]
    return dict(
        work=-24 * H * S * m2 / (2 * K * D),
        clock=hand * a,
        slowness=optical * a,
        light_per_clock=optical / hand,
        impulse=-hand * a * H * H * u[0, 0] / len(sites),
    )


def stations():
    i, j = np.mgrid[-3 * R : 3 * R + 1, -R : R + 1]
    mask = abs(2 * i + j - R) < 3 * R
    return np.stack([i[mask], j[mask]], axis=1)


def shaped_kernel(points, weights):
    """Pull the detector back to one encounter. Coherent emission from seven faces."""
    pad = R // 2 + 2
    w = np.zeros((2 * pad + 1,) * 2)
    for (i, j), k in r.FLOWER.items():
        w[2 + i : 2 + i + len(weights), pad + j] += k * weights
    return b.parent.t.f.lens.history(b.first(w), T, points - [0, R])


def weight(points, width=WIDTH):
    row = b.plane()
    n = np.arange(T + 1)
    filt = (1 - (2 * np.arange(width + 1) / width - 1) ** 2) ** 6
    direct = np.convolve(row[:, 2 * R], filt)[: T + 1]
    y = direct**2 / (direct @ direct)
    mean = n @ y
    delay = 2 * (n - mean) * direct / (direct @ direct)
    dt = np.gradient(direct)
    angle = -b.parent.C * dt / (dt @ dt)
    j = points[:, 1] + R
    incoming = 4 * row[:, j] + 2 * (row[:, j - 1] + row[:, j + 1])

    def pull(read, aperture):
        adjoint = np.convolve(read[::-1], filt)[: T + 1]
        kernel = shaped_kernel(points, aperture)
        rows = []
        for block in np.array_split(kernel, min(16, len(points)), axis=1):
            rows.append(fftconvolve(adjoint[:, None], block, axes=0)[: T + 1][::-1])
        return incoming * np.column_stack(rows)

    x = np.arange(-R // 2, R // 2 + 1)
    w = np.maximum(1 - (3 * x / R) ** 2, 0) ** 6
    w /= w.sum()
    return y, pull(delay, w), pull(angle, w * x / (w @ x**2))


def stationary(
    tail,
    err,
    last_loss,
    last_chi,
    source,
    receiver,
    wt,
    wa,
    mean,
    end,
    mid,
    markers,
    scores,
):
    """The lead tends to infinity after the two rate derivatives."""
    (l2, c2), (l4, c4) = taylor(source, receiver)
    loss = last_loss + l2 * tail
    chi = last_chi + c2 * tail
    bound_l = l4 * tail**2
    bound_c = c4 * tail**2
    movement = H**2 * scores[:, 0] / len(scores)
    return dict(
        fixed_clock=[loss[end], loss[mid]],
        minimum_clock_lower=(loss - bound_l).min(),
        minimum_chi_lower=(chi - bound_c).min(),
        maximum_chi_upper=(chi + bound_c).max(),
        impulse=(loss[markers] @ movement).tolist(),
        paired=-wt @ chi,
        endpoint=-wt @ chi - mean * loss[end],
        angle=-wa @ chi,
        cosine_bound=dict(
            impulse=(bound_l[markers] @ abs(movement)).tolist(),
            endpoint=abs(wt) @ bound_c + mean * bound_l[end],
            angle=abs(wa) @ bound_c,
        ),
        refinement=dict(
            endpoint=abs(c2) * (abs(wt) @ err) + mean * abs(l2) * err[end],
            angle=abs(c2) * (abs(wa) @ err),
        ),
    )


def run():
    points = stations()
    index = {tuple(z): i for i, z in enumerate(points)}
    end, mid = index[0, R], index[R // 2, 0]
    sites, _, scores = r.observer()
    markers = np.array(
        [[index[tuple(z + [i, 0])] for z in sites] for i in (16, 32, 48, 64)]
    )
    g = r.tape(points, r.FLOWER, T + LEAD)
    y, wt, wa = weight(points)
    A, B = T + LEAD + 1, len(points) * (T + 1)
    mean = y @ np.arange(T + 1)
    hi = r.power(points, 288)["both"]
    err = abs(hi - r.power(points, 224)["both"])
    tail = hi - np.einsum("ij,ij->j", g, g)
    assert tail.min() > 0
    records = {}
    for tag, (sender, reader) in CASES.items():
        loss, chi = measure(g, sender, reader)
        np.cumsum(loss, axis=0, out=loss)
        np.cumsum(chi, axis=0, out=chi)
        loss = loss[LEAD:]
        chi = chi[LEAD:]
        impulse = H * H * (loss[0, markers] @ scores[:, 0]) / len(sites)
        clock = y @ np.r_[0.0, loss[:-1, end].cumsum()]
        paired = -np.sum(wt * chi)
        bearing = -np.sum(wa * chi)
        records[tag] = dict(
            limit=constants(sender, reader),
            all_ages=stationary(
                tail,
                err,
                loss[-1],
                chi[-1],
                sender,
                reader,
                wt.sum(axis=0),
                wa.sum(axis=0),
                mean,
                end,
                mid,
                markers,
                scores,
            ),
            launch_clock=[loss[0, end], loss[0, mid]],
            launch_slowness=[64 * chi[0, i] / (2 * H) for i in (end, mid)],
            impulse=impulse.tolist(),
            paired=paired,
            elapsed_loss=clock,
            endpoint=paired - clock,
            angle=bearing,
            per_pair=[(paired - clock) / (A * B), bearing / (A * B)],
            minimum_clock=loss.min(),
            minimum_chi=chi.min(),
            maximum_chi=chi.max(),
        )
    return dict(
        r=R,
        lead=LEAD,
        stop=T,
        width=WIDTH,
        arrival=mean,
        tail_after=T + LEAD,
        min_tail=tail.min(),
        visibility=V,
        source_slots=A,
        receiver_slots=B,
        marker_radii=[16, 32, 48, 64],
        records=records,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run()
    if args.verify:
        r.check(result, json.loads((HERE / "readings.json").read_text()))
        print("Verified matched release, hand and light comparisons.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
