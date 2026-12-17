"""Recover twelve hidden one-stock responses from scalar questions on positive cuts.

P and T have private labels at P. The reader gets a table of single-bit
frequencies for each of eight settings. No origin or destination of an
individual stock enters the inversion. All delays are settings of a supplied
lottery. The continuum current argument is separate (SKY_INVERSE.md).
"""

import json
from itertools import product
from math import sqrt

import numpy as np

from . import compass_map as survey
from .registration import digest

RECORD = survey.HERE / "sky_corner.json"
ATTEMPTS = 2**44
EPS = 1e-6
G = 1 / sqrt(5)
SLOPES = np.array([-1, -G, G])
LEVELS = np.r_[SLOPES, 1]
CORNERS = np.array(list(product((0, 1), repeat=3)))
SIGNS = (-1) ** (3 - CORNERS.sum(axis=1))
KNOTS = np.arange(4, 7)
PILOT = "d08e7e5fddd635224f363d3af9b420bc04caaf4e04689bf72fdf0af6de02af7b"


def register(team):
    # No native port numbers. Three common exits fix the frame.
    links = survey.correspond(team)[0]
    anchors = [team["ports"]["P"][links["P" + j][0]] for j in "KVW"]
    rows = team["counts"]["P"]
    rank = survey.stock(rows, anchors)["rank"]
    a = np.array(rows) / survey.N
    q = np.eye(12) - np.ones((12, 12)) / 12
    v = np.linalg.eigh(q @ ((a + a.T) / 2) @ q)[1][:, -rank:]
    g = (12 / rank) * (v @ v.T)
    gram = LEVELS[np.argmin(abs(g[:, :, None] - LEVELS), axis=2)]
    assert rank == 3 and np.max(abs(gram - g)) < survey.GRAM
    assert np.allclose(gram @ gram, 4 * gram)
    return gram, anchors


def align(first, second):
    """Return the port in the second survey corresponding to each port in the first."""
    a, p = first
    b, q = second
    keys = {tuple(k): i for i, k in enumerate(b[:, q])}
    match = [keys[tuple(k)] for k in a[:, p]]
    assert len(set(match)) == 12 and np.array_equal(b[np.ix_(match, match)], a)
    return match


def delays(gram):
    # Axes in order: target, starting knot, binary corner, hidden port.
    dt = (gram[:, :, None] - SLOPES) / (1 - SLOPES)
    times = (
        KNOTS[None, :, None, None]
        + np.einsum("ijr,br->ibj", dt, CORNERS)[:, None, :, :]
    )
    assert times.min() > 0.99 and times.max() < 9.01
    return times


def invert(frequencies):
    """Only scalar frequencies, the corner ordering and the known blank tail."""
    third = 12 * (np.asarray(frequencies) @ SIGNS)
    return -third @ np.array([[1, 0, 0], [3, 1, 0], [6, 3, 1]])


def obstruction(gram):
    # P_3(n dot n_0), orthogonal to all angular moments up to degree two.
    t = gram[0]
    a = (5 * t**3 - 3 * t) / 2
    s = delays(gram)
    alternative = 0.5 + a * s**2 / 200
    assert alternative.min() > 0 and alternative.max() < 1
    err = np.max(abs(alternative.mean(axis=-1) - 0.5))
    assert err < 1e-14
    return {
        "degree_ranks": [
            int(np.linalg.matrix_rank(sum(gram**j for j in range(i + 1))))
            for i in range(4)
        ],
        "largest_scalar_change": float(err),
        "port_change_at_six": float(0.18 * a[0]),
    }


def make():
    raw = json.loads(survey.RAW.read_bytes())
    record = json.loads(RECORD.read_bytes())
    assert digest(survey.RAW) == PILOT == record["pilot_sha256"]
    for field in (
        "release",
        "run",
        "manifest_sha256",
        "registration_sha256",
        "seed",
        "names",
    ):
        assert record[field] == raw[field]
    assert record["attempts"] == ATTEMPTS
    frames, records, inferred = {}, {}, {}
    for label in "PT":
        frame = register(raw["teams"][label])
        frames[label] = frame
        gram, anchors = frame
        hits = np.array(record["corners"][label])
        assert hits.shape == (12, 3, 8) and hits.min() >= 0 and hits.max() <= ATTEMPTS
        inferred[label] = invert(hits / ATTEMPTS)
        records[label] = {
            "anchor_ports": anchors,
            "recovered": inferred[label].tolist(),
            "window_control": obstruction(gram),
        }
    right, ports = frames["T"]
    match = align(frames["P"], frames["T"])
    wrong = align(frames["P"], (right, [ports[1], ports[0], ports[2]]))
    dif = np.max(abs(inferred["P"] - inferred["T"][match]))
    scrambled = np.max(abs(inferred["P"] - inferred["T"][wrong]))
    assert dif < 2 * 960 * EPS and scrambled > 0.1
    # Open fresh, individually addressed controls only after both inversions.
    for label in "PT":
        singles = np.array(record["direct"][label])
        assert (
            singles.shape == (12, 3)
            and singles.min() >= 0
            and singles.max() <= ATTEMPTS
        )
        error = np.max(abs(inferred[label] - singles / ATTEMPTS))
        assert error < 961 * EPS
        records[label].update(direct_error=float(error))
    return {
        **{
            k: raw[k]
            for k in (
                "manifest_sha256",
                "run",
                "release",
                "seed",
                "registration_sha256",
                "names",
            )
        },
        "pilot_sha256": PILOT,
        "attempts": ATTEMPTS,
        "sky_corner_sha256": digest(RECORD),
        "teams": records,
        "P_to_T": match,
        "discrepancy": float(dif),
        "exchange_K_V_discrepancy": float(scrambled),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
