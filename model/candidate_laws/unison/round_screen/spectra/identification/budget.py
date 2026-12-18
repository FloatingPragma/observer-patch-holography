"""Compare Arc's delivered echoes with the expanding comoving relay hypothesis."""

import argparse
import json
from math import exp, expm1, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from .... import versions
from ... import radar, receive, series
from . import impulse, messages, single

MATCH = 2*pi/log(3)


def home_bound(history, risk):
    """Lower constant angle from the complete pre-launch cosine hand at home 0."""
    reads = np.flatnonzero(history)
    gaps = np.diff(np.r_[-1, reads])
    signs = history[reads]
    reference = np.prod((1+signs*np.cos(gaps*versions.THETA))/2)
    minus = gaps[signs < 0]

    def score(theta):
        bound = np.prod(np.sin(np.minimum(minus*theta, pi)/2)**2)
        return bound-risk*reference

    low = 0. if not len(minus) or reference == 0 else brentq(score, 0., pi)
    return dict(gaps=gaps.tolist(), signs=signs.tolist(), reference=float(reference),
                risk=risk, lower=low)


def shared_bound(hands, start, end, risk):
    """Any common sequence of nonnegative increments on matched even-home records."""
    if not 0 < start < end <= len(hands):
        raise ValueError("need a preceding reset window and complete records")
    even = hands[:, ::2]
    selected = np.where(even[start-1:end-1] != 0, even[start:end], 0)
    counts = np.count_nonzero(selected, axis=1)
    negative = np.sum(selected < 0, axis=1)
    low = 2*sqrt(risk*negative.sum()/counts.max()) if counts.max() else 0.
    return dict(trials=counts.tolist(), minus=negative.tolist(), risk=risk, lower=low)


def limit(first, gap):
    """Largest possible conversion given lower bounds on both rotation sums."""
    if min(first, gap) <= 0:
        return None
    return brentq(lambda x: expm1(-x*first)+exp(-x*gap), 0., 1/min(first, gap))


def comparison(first, gap):
    return dict(first_angle=first, gap_angle=gap, conversion_limit=limit(first, gap),
                matched_sum=exp(-MATCH*first)+exp(-MATCH*gap))


def constant(first, gap, last):
    """Also require the last observed return, with elapsed time counted at home 0."""
    if not (0 < first < last and gap > 0):
        raise ValueError("need a shorter first bound and a later send")

    def ratio(gamma):
        if gamma == 0:
            return last/first
        return exp(-gap*gamma)*expm1(-last*gamma)/expm1(-first*gamma)

    return dict(horizon=limit(first, gap),
                finite_return=brentq(lambda x: ratio(x)-1, 0., limit(first, gap)))


def waiting(gamma, offsets, spans):
    """Allow a faster optical route and an unknown nonnegative wait per exchange."""
    budgets = [exp(-gamma*t)*(-expm1(-gamma*r)) for t, r in zip(offsets, spans, strict=True)]
    distance = min(budgets)/4
    return dict(gamma=gamma, distance=distance, waits=[v-2*distance for v in budgets])


def route(faces, matrix):
    """One-corner and actual differential paths. Count lags between rate samples."""
    home, relay = faces[0], faces[radar.B]
    i, j = impulse.sides(np.asarray(faces)).T
    graph = csr_matrix((np.ones(len(i)), (i, j)), shape=matrix.shape)
    hops = shortest_path(graph, directed=False, unweighted=True, indices=home)[:, relay]
    lag = int(hops.min())
    signed = int(hops[1:, :2].min())
    a, b = np.unravel_index(hops.argmin(), hops.shape)
    # Check attainment separately with the observed response, in both directions.
    paths = []
    for src, dst, pair, other in ((home[a], relay[b], home[1:], relay[:2]),
                                  (relay[b], home[a], relay[:2], home[1:])):
        initial = np.zeros((matrix.shape[0], 2))
        initial[src, 0] = initial[pair[0], 1] = 1.
        initial[pair[1], 1] = -1.
        rates = impulse.propagate(matrix, initial, signed+1)
        direct = rates[:, dst, 0]
        contrast = rates[:, other[0], 1]-rates[:, other[1], 1]
        if (np.flatnonzero(direct).tolist()[:1] != [lag]
                or np.flatnonzero(contrast).tolist()[:1] != [signed]):
            raise ValueError("unsupported first response")
        paths.append(dict(corners=[src, dst], direct=direct.tolist(), signed=contrast.tolist()))
    return dict(hops=hops.astype(int).tolist(), paths=paths, any_round=2*lag+1,
                signed_round=2*signed+1)


def dates(bank, samples, taps):
    home, relay = single.read_series(bank, samples, taps)
    listener = series.Listen("rx", radar.TRIGGER)
    for row in samples:
        listener.accept(row[2, 0]-row[3, 0])
    if not (home["match"] and relay["match"]
            and listener.crossings == relay["read"]["hits"]
            and [x+1 for x in listener.crossings] == relay["sent"]):
        raise ValueError("unmatched signal or reply")
    sends, returns = ([x["age"] for x in home[key]] for key in ("launch", "clocks"))
    if (sends != list(series.SEND)
            or sends != [x-1-series.OFFSET for x in home["sent"]]
            or returns != [x-series.OFFSET for x in home["read"]["hits"]]
            or len(returns) != len(sends)):
        raise ValueError("missing or inconsistent pilot dates")
    return dict(openings=home["sent"], triggers=listener.crossings, replies=relay["sent"],
                receipts=home["read"]["hits"], sends=sends, returns=returns)


def measure():
    ref, book, pair = receive.both(1804)
    faces = ref["faces"]
    matrix, _ = single.fit(faces, book["rate"])
    taps = single.filter_coefficients(single.spectrum(matrix)[0][-1])
    logbook, tape, hands, home = receive.load_with_hands(series.SEED, folder=series.DIRECTORY)
    relay = receive.load(series.SEED, radar.B, folder=series.DIRECTORY)[2]
    expected = messages.deposit(series, messages.SERIES)["active"]["receipts"]
    if (dict(home=home, relay=relay) != expected
            or home["active_sha256"] != relay["active_sha256"]
            or {0, 2}.issubset(logbook["final_loads"])):
        raise ValueError("wrong settlement or receivers")
    samples = messages.extract(faces, logbook, tape["rate"])
    timing = dates(messages.templates(matrix, faces), samples, taps)
    paths = route(faces, matrix)
    lag = paths["any_round"]
    start = timing["openings"][0]-1
    offsets = [x-timing["sends"][0] for x in timing["sends"]]
    spans = [b-a for a, b in zip(timing["sends"], timing["returns"], strict=True)]
    gap = offsets[-1]
    end = timing["receipts"][-1]
    if np.any(hands[start:end, [0, radar.B]]):
        raise ValueError("unexpected local hand reads")
    private = home_bound(hands[:start, 0], .01)
    early = shared_bound(hands, start, start+lag, .02)
    across = shared_bound(hands, start, start+gap, .02)
    return dict(law="Unison Arc", calibration=pair["first"]["active_sha256"],
                series=messages.SERIES, receivers=expected, paths=paths, timing=timing,
                clock_conversion=MATCH, constant_per_interval=constant(lag, gap, spans[-1]),
                private=private, first=early, gap=across,
                fixed=comparison(lag*private["lower"], gap*private["lower"]),
                variable=comparison(early["lower"], across["lower"]),
                faster_control=waiting(MATCH*versions.THETA, offsets, spans))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(measure(), indent=2, allow_nan=False)+"\n", encoding="utf-8")
