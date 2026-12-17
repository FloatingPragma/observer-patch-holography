"""Ordered pulses from angular colour gains and one surface-current channel.

The generator uses one measured comparison per path step and per direction.
It never constructs Cartesian station positions, optical distances, a horizon
radius or a channel-to-station flight time. The free current limit and the
coupling of its sampling windows to the gains are supplied instruments.
"""

import argparse
import gzip
import hashlib
import json
from math import pi

import numpy as np

from ..conformal_path import sky
from . import flight, meetings, one_colour
from . import meeting_source as source
from .registration import HERE, digest

FILE = HERE / "sky_pulses.json.gz"
WIDTH = 0.12
STEP = 1 / 32
TIMES = STEP * np.arange(-112, 113)
ORDERS = (0, 8, 16, 32, 64)
TEAMS = ("ACE", "BD")
VENUES = list("ABCDEFG") + ["AC"]  # AC uses the mean pass rate of A and C
# The last seven settings ask about one marked colour on the registered tree.
# At five all six launches have the same sighting distribution mean.
MOVING = ["five"] + [f"seven-{k}" for k in range(6)]
STOPS = VENUES + MOVING


def rays(bank, order):
    ports = flight.spectrum()
    if not order:
        return np.full(12, 1 / 12), ports
    # Vary the polarization of the same three-level detector. Choose the
    # basis using three of the twelve local settings, separately per bank.
    pilot = ports[[0, 1, 4] if bank == 0 else [5, 8, 9]]
    gram = np.einsum("aij,bji->ab", pilot, pilot - pilot.conj()).real
    weights, quadrature = sky.channels(order)
    expansion = quadrature[:, 1:] @ np.linalg.inv(np.linalg.cholesky(gram))
    j = np.einsum("ai,ijk->ajk", expansion, pilot - pilot.conj())
    p = (j @ j + j) / 2
    assert abs(p @ p - p).max() < 1e-12
    return weights / (4 * pi), p


def steps(archive, bank):
    # Two slots suffice for each of the seven paths from C. Zero pads a
    # shorter path. Only the named team's local end of a link is retained.
    links = source.inspect(archive)
    names = source.FORK
    ballots = np.zeros((7, 12))
    visited = {2}
    for i, j in ((2, 1), (2, 3), (1, 0), (1, 5), (3, 4), (3, 6)):
        assert i in visited and j not in visited
        p, q, _ = links[names[i]][names[j]]
        ballots[j] = ballots[i]
        if (i in (1, 3)) == bool(bank):
            ballots[j, p] += 1
        else:
            ballots[j, q] -= 1
        visited.add(j)
    return ballots


def settings(table):
    # Use the actual terminal sightings of one mark, no estimates from
    # the readers and no optical data. All launch labels are private.
    raw = json.loads((HERE / "one_colour.json").read_bytes())
    shifts = np.array(raw["kinematics"]["perturbations_of_43_each"])
    prep = np.vstack([43 + shifts, 43 - shifts])
    assert (prep >= 0).all() and (prep.sum(axis=1) == 301).all()
    signals = (prep @ table[7]) / (301 * 64)
    # One representative at five. Equality of the mean at all six starts
    # is independently checked from the port responses.
    at_five = (prep @ table[5]) / (301 * 64)
    return np.vstack(
        [np.eye(7), np.eye(7)[[0, 2]].mean(axis=0), at_five[:1], signals]
    ), at_five


def gains(profile, ballots, polarized):
    # A random slot reports +1, 0, -1. A zero gives a fair bit.
    # Reverse the bit on a reverse traversal. Twice the resulting pass
    # probability selects the sampling window of this surface current.
    p = flight.spectrum()
    signed = np.einsum("aij,bji->ab", p - p.conj(), polarized).real
    response = ballots @ signed / 2
    f = 1 + profile @ response
    assert f.min() > 0 and f.max() < 2
    return f


def ordered(weights, f, pairs):
    """Record the current commutator of two Gaussian windows on the log axis.

    For delay s>0 the station reads at s=f*exp(-t). Smearing with amplitude
    exp(-t) gives g(-log(s)+log(f)-t0)/f against ds. The antisymmetric current
    comparison is the integral of the first window times the derivative of
    the second, up to one common sign and coupling. Use linear correlations
    on zero-padded histories. No fitted delay enters the integral.
    """
    v = STEP * np.arange(-112, 113)
    n = 512
    total = np.zeros((len(pairs), n // 2 + 1), complex)
    # Fourier summation over local samples accelerates the ordinary
    # non-cyclic correlation. The detector sees a signed time series.
    for i in range(0, len(weights), 96):
        a = f[:, i : i + 96, None]
        x = v + np.log(a)
        window = np.exp(-0.5 * (x / WIDTH) ** 2) / (a * np.sqrt(2 * pi) * WIDTH)
        first = np.fft.rfft(window, n, axis=-1).conj()
        second = np.fft.rfft(-x * window / (WIDTH**2), n, axis=-1)
        w = weights[i : i + 96]
        for k, (j, r) in enumerate(pairs):
            total[k] += np.einsum("ab,ab,a->b", first[j], second[r], w)
    trace = np.fft.irfft(total, n, axis=-1) * STEP
    return trace[:, np.arange(-112, 113)]


def read():
    archive, frames = meetings.read()
    assert frames["source_sha256"] == digest(source.FILE)
    table = one_colour.counts(frames["fork"], "terminal")
    profile, starts = settings(table)
    # Upper triangle of the eight fixed stations. The later measurements
    # use B, C, D and F for location. G is held out.
    pairs = [(i, j) for i in range(len(VENUES)) for j in range(i, len(VENUES))]
    pairs += [
        (i, j) for i in range(len(VENUES), len(STOPS)) for j in (1, 2, 3, 5, 6, i)
    ]
    rows = []
    for bank, team in enumerate(TEAMS):
        ballots = steps(archive, bank)
        assert abs(np.diff(starts @ ballots, axis=0)).max() < 1e-12
        # The four references must span three independent directions.
        traces = []
        for order in ORDERS:
            weights, polarized = rays(bank, order)
            f = gains(profile, ballots, polarized)
            row = ordered(weights, f, pairs)
            traces.append({"bearings": len(weights), "trace": row.round(11).tolist()})
        rows.append({"team": team, "tapes": traces})
    return {
        "manifest_sha256": archive["manifest_sha256"],
        "contacts_sha256": digest(source.FILE),
        "sightings_sha256": digest(meetings.RECEIPT),
        "selection_sha256": digest(HERE / "one_colour.json"),
        "labels": STOPS,
        "pairs": pairs,
        "time": TIMES.tolist(),
        "width": WIDTH,
        "receivers": rows,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    incoming = json.dumps(read(), separators=(",", ":")).encode()
    if args.verify:
        assert gzip.decompress(FILE.read_bytes()) == incoming
    else:
        FILE.write_bytes(gzip.compress(incoming, mtime=0))
    print(hashlib.sha256(incoming).hexdigest())
