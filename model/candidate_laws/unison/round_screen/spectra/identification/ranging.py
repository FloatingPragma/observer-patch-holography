"""Identify a single remote launch from two corners at home 0."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ... import crests, transit
from . import impulse
from .response import sides

ARCHIVE = "6c2052517f9d4b60e5102c3beaaedcc59caa0f610be814be3d5652c075696310"
LENGTH = 256
SAMPLES = 4


def trace(record, pair):
    return np.asarray([record["rates"][record["sites"].index(i)] for i in pair]).T


def subtract(rates, bank, ping):
    """Remove only the sender's own known inputs. Rows of bank are source, A+, A-."""
    residual = rates - crests.OUT*bank[:len(rates), 0]
    if ping:
        out = bank[:len(rates)-crests.EMIT]
        residual[crests.EMIT:] -= crests.OUT*(out[:, 1] - out[:, 2])
    return residual


def read_age(samples, reference):
    """Match a short common signal, allowing unknown nonnegative gain."""
    shapes = np.lib.stride_tricks.sliding_window_view(reference, len(samples))
    power = np.sum(shapes**2, axis=1)
    scale = np.divide(shapes @ samples, power, out=np.zeros_like(power), where=power > 0)
    error = np.linalg.norm(samples[None, :] - shapes*scale.clip(min=0)[:, None], axis=1)
    first, next_best = np.argsort(error, kind="stable")[:2]
    margin = float((error[next_best]-error[first])/2)
    age = int(first+len(samples)) if margin > 0 else None
    return dict(age=age, error=float(error[first]), margin=margin)


def locate(response, trace, edges):
    """Compare every signed dipole and opening, using only the supplied prefix."""
    # P_t maps unit launches to rates at lag t. response[t, i, :] contains
    # the two local readings for a unit input at i.
    count = len(trace)
    if response.shape[0] < count or trace.shape[1] != response.shape[2]:
        raise ValueError("incomplete response dictionary")
    shapes = response[:count, edges[:, 0]] - response[:count, edges[:, 1]]
    result = match(shapes, trace)
    for fit in (result["estimate"], result["competitor"]):
        if fit is not None:
            i = fit.pop("source")
            fit["edge"] = (edges[i] if fit["gain"] >= 0 else edges[i, ::-1]).tolist()
            fit["gain"] = abs(fit["gain"])
    return result


def match(shapes, trace):
    """Find a source, opening and signed amplitude among shifted local waveforms."""
    count = len(trace)
    if shapes.shape[0] != count or shapes.shape[2] != trace.shape[1] or shapes.shape[1] < 2:
        raise ValueError("incomplete response dictionary")
    # For each possible start, shift the trace to the left and pad with zero.
    lag = np.arange(count)
    targets = np.vstack((trace, np.zeros_like(trace)))[lag[:, None] + lag]
    products = targets.reshape(count, -1) @ shapes.transpose(1, 0, 2).reshape(shapes.shape[1], -1).T
    power = np.cumsum(np.sum(shapes**2, axis=2), axis=0)[::-1]
    amplitudes = np.divide(products, power, out=np.zeros_like(products), where=power > 0)
    score = products*amplitudes
    # Also allow a zero response. The residual is computed directly for
    # the two leading candidates to avoid cancellation at high signal.
    picks = np.argsort(-score.ravel(), kind="stable")[:2]
    fits = []
    for t, i in zip(*np.unravel_index(picks, score.shape), strict=True):
        gain = amplitudes[t, i]
        error = trace.copy()
        error[t:] -= gain*shapes[:count-t, i]
        fits.append(dict(opening=int(t+1), source=int(i), gain=float(gain),
                         error=float(np.linalg.norm(error))))
    fits.sort(key=lambda f: f["error"])
    best, other = fits
    gap = (min(other["error"], float(np.linalg.norm(trace))) - best["error"])/2
    return dict(prefix=count, estimate=best if gap > 0 else None,
                competitor=other, margin=max(0., gap))


def witness(matrix, pair):
    """Change one edge without changing the monopole launch on its reflection plane."""
    i, j = pair
    other = matrix.tolil()
    change = -(matrix[i, j]+matrix[j, i])/4
    other[i, j] += change
    other[j, i] += change
    other[i, i] -= change
    other[j, j] -= change
    return other.tocsr()


def templates(matrix, source, pair):
    # Propagate the transposed rule at the two receivers. Reciprocity
    # of fitted coefficients is not assumed in the inversion.
    basis = np.zeros((matrix.shape[0], 2))
    basis[pair[0], 0] = basis[pair[1], 1] = 1.
    response = impulse.propagate(matrix.T, basis, LENGTH)
    return response, response[:, [source, *pair]]


def first_return(local):
    marker = transit.mark(local[:, 0]-local[:, 1], crests.RETURN)
    return None if marker is None else marker[0]


def predict(response, fit, length):
    guess = fit["estimate"]
    start = guess["opening"]-1
    i, j = guess["edge"]
    out = np.zeros((length, 2))
    out[start:] = guess["gain"]*(response[:length-start, i] - response[:length-start, j])
    return out


def in_time(rates, reference, write):
    return read_age(rates[write-SAMPLES:write].mean(axis=1), reference)


def clock_scores(rates, reference):
    return sum(in_time(rates, reference, j)["age"] == j for j in range(SAMPLES, len(rates)+1))


def decode(rates, ping, edges, response, local, alternative):
    clean = subtract(rates, local, ping)
    control = subtract(rates, alternative, ping)
    arrival = first_return(clean)
    result = dict(crest=arrival, raw=first_return(rates), changed=first_return(control),
                  peak=float(np.max(abs(clean[:, 0]-clean[:, 1]))))
    if arrival is None:
        return result
    at = arrival+1
    common = local[:, 0].mean(axis=1)
    result.update(send=in_time(rates, common, crests.EMIT), confirm=in_time(rates, common, at),
                  at_confirmation=locate(response, clean[:at], edges),
                  correct_windows=clock_scores(rates, common))
    cut = arrival+32
    if cut >= len(clean):
        return result
    fit = locate(response, clean[:cut], edges)
    prediction = predict(response, fit, len(clean))
    suffix = clean[cut:]
    result.update(later=fit, held_writes=len(suffix),
                  relative_error=float(np.linalg.norm(suffix-prediction[cut:])/np.linalg.norm(suffix)))
    return result


def compare(faces, prefix):
    raw = crests.RESULT.read_bytes()
    if sha256(raw).hexdigest() != ARCHIVE:
        raise ValueError("unrecognized placement study")
    book = json.loads(raw)
    matrix, fit = impulse.identify(faces, prefix)
    edges = sides(faces)
    pair = crests.A
    source = int(faces[0, 0])
    if set(faces[0]) != {source, *pair}:
        raise ValueError("wrong sender")
    response, local = templates(matrix, source, pair)
    changed = witness(matrix, pair)
    _, alternative = templates(changed, source, pair)
    control = impulse.propagate(changed, prefix[0], len(prefix))

    def local_read(record, ping):
        own = [[1, source, crests.OUT]]
        if ping:
            own.extend(sorted(map(list, crests.drives(crests.EMIT, pair, crests.OUT))))
        if [shot for shot in record["shots"] if shot[1] in faces[0]] != own:
            raise ValueError("unrecognized local drive")
        return decode(trace(record, pair), ping, edges, response, local, alternative)

    # No relay address, timing, matched baseline or second detector reaches decode.
    reads = [local_read(r, True) for r in book["live"]]
    result = dict(law="Unison Arc", study=ARCHIVE, seed=book["seed"], fit=fit,
                  edges=len(edges), calibration_error=float(np.max(abs(prefix-control))),
                  quiet=local_read(book["silent"], False), disabled=local_read(book["disabled"], True))
    reference = np.zeros(matrix.shape[0])
    reference[source] = 1.
    common = impulse.propagate(matrix, reference, LENGTH)
    rows = []
    for (home, relay), record, reading in zip(crests.RELAYS.items(), book["live"], reads, strict=True):
        first, second = record["receipts"]
        if (first["active_sha256"] != second["active_sha256"] or first["receiver"] != 0
                or second["receiver"] != home or not set(relay) <= set(faces[home])):
            raise ValueError("unmatched receipts or relay")
        # Score against the reported opening only after the inference.
        shots = [(t, site, gain) for t, site, gain in record["shots"] if site in relay]
        if len(shots) != 2 or shots[0][0] != shots[1][0]:
            raise ValueError("missing single relay launch")
        start = shots[0][0]-1
        ordered = [v for _, v, _ in sorted(shots, key=lambda x: -x[-1])]
        if tuple(ordered) != relay or {g for _, _, g in shots} != {-crests.BACK, crests.BACK}:
            raise ValueError("incorrect signed preparation")
        target = trace(record, relay)
        self_clock = common[:, relay].mean(axis=1)
        relay_clock = in_time(target, self_clock, start)
        relay_crest = transit.mark(target[:, 0]-target[:, 1], crests.THRESHOLD)
        if relay_crest is None or relay_crest[0]+1 != start:
            raise ValueError("unverified local trigger")
        confirmed = reading["confirm"]["age"]
        elapsed = [relay_clock["age"]-reading["send"]["age"], confirmed-relay_clock["age"]]
        # Independent waveform test including the matched controls.
        outgoing = crests.difference(book["disabled"], relay) - crests.difference(book["silent"], relay)
        incoming = crests.difference(record, pair) - crests.difference(book["disabled"], pair)
        forecast = response[:, relay[0]]-response[:, relay[1]]
        predicted = forecast[:, 0]-forecast[:, 1]
        lags = len(incoming)-start
        left = outgoing[crests.EMIT:crests.EMIT+lags]/crests.OUT
        right = incoming[start:]/crests.BACK
        discrepancies = [float(np.max(abs(predicted[:lags]-measured))) for measured in (left, right)]
        rows.append(dict(home=home, sites=list(relay), opening=start+1, active=first["active_sha256"],
                         measured=reading, relay_clock=relay_clock, legs=elapsed,
                         relay_correct=clock_scores(target, self_clock),
                         lags=lags, errors=discrepancies, matched_crest=transit.mark(incoming, crests.RETURN)[0]))
    result["live"] = rows
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--prefix", type=Path, help="deposit the 24 calibration differences")
    args = parser.parse_args()
    faces, rates, training = impulse.paired(args.archive, 3, 1804)
    prefix = np.ascontiguousarray(rates[:24], dtype="<f8")
    if args.prefix:
        np.savez_compressed(args.prefix, response=prefix)
    result = dict(training=training, prefix_sha256=sha256(prefix.tobytes()).hexdigest(),
                  **compare(faces, prefix))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)
                           + "\n", encoding="utf-8")
