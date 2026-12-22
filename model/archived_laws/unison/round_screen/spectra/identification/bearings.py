"""Identify off-axis Arc launches from local rates before opening any launch report."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ... import crests, receive
from . import beacon_replay, impulse, ranging, single

MANIFEST = "04e297e11266a2921fe688b7034b61be65f9182c2a4ef3375053864b534fadb5"
HERE = Path(__file__).parent


def histories(folder):
    raw = (folder/"beacons.json").read_bytes().replace(b"\r\n", b"\n")
    if sha256(raw).hexdigest() != MANIFEST:
        raise ValueError("unrecognized Collider receipts")
    book = json.loads(raw)
    if book["collider"] != beacon_replay.KERNEL or book["observers"] != list(beacon_replay.OBSERVERS):
        raise ValueError("changed instrument")
    with np.load(folder/"beacons.npz", allow_pickle=False) as data:
        if sorted(data.files) != sorted(map(str, beacon_replay.PLAN)):
            raise ValueError("missing trial")
        for seed, entry in zip(beacon_replay.PLAN, book["histories"], strict=True):
            samples = data[str(seed)]
            n = min(entry["writes"], beacon_replay.LENGTH)
            if (seed != entry["seed"] or samples.shape != (3, n, 3)
                    or sha256(samples.tobytes()).hexdigest() != entry["traces"]):
                raise ValueError("changed local rates")
            yield samples, entry


def listen(bank, samples):
    """Report one signed corner impulse, silence, or an unresolved waveform."""
    level = float(np.max(abs(samples)))
    if level < 512:
        return dict(peak=level, decision="quiet")
    shapes = bank[:len(samples)]
    result = ranging.match(shapes, samples)
    norm = float(np.linalg.norm(samples))
    fit = result["estimate"]
    if fit is None or fit["error"] > .1*norm or result["margin"] <= 1e-9*norm:
        return dict(peak=level, decision="unresolved")
    return dict(peak=level, decision="launch", source=fit["source"], opening=fit["opening"],
                gain=fit["gain"], relative=fit["error"]/norm, margin=result["margin"])


def banks(faces, matrix):
    def local(sites):
        basis = np.zeros((matrix.shape[0], 3))
        basis[sites, np.arange(3)] = 1.
        return impulse.propagate(matrix.T, basis, beacon_replay.LENGTH)

    return [local(faces[i]) for i in beacon_replay.OBSERVERS]


def late(bank, samples):
    """Infer age at the first sample, source and signed gain from an undated excerpt."""
    n = len(samples)
    if np.max(abs(samples)) < 512:
        return dict(decision="quiet")
    if n > len(bank):
        raise ValueError("excerpt outside dictionary")
    # Accumulate across time without materializing the full window dictionary.
    m = len(bank)-n+1
    norm = np.linalg.norm(samples)
    dot = sum(bank[k:k+m] @ row for k, row in enumerate(samples))
    power = np.vstack((np.zeros(bank.shape[1]), np.cumsum(np.sum(bank**2, axis=2), axis=0)))
    power = power[n:]-power[:-n]
    gain = np.divide(dot, power, out=np.zeros_like(dot), where=power > 0)
    score = dot*gain
    best = np.argsort(-score.ravel(), kind="stable")[:2]
    choices = []
    for lag, site in zip(*np.unravel_index(best, score.shape), strict=True):
        amplitude = gain[lag, site]
        residual = samples-amplitude*bank[lag:lag+n, site]
        choices.append((float(np.linalg.norm(residual)), int(lag), int(site), float(amplitude)))
    (error, age, source, amplitude), other = sorted(choices)
    gap = (min(other[0], norm)-error)/2
    if gap <= 1e-9*norm or error > .1*norm:
        return dict(decision="unresolved")
    return dict(decision="launch", source=source, age=age, gain=amplitude,
                relative=float(error/norm), margin=float(gap))


def compare(models, samples, drive):
    # At different local cuts withhold the origin, the prefix, the future
    # and every report from other stations. The first 32 samples set the fit.
    results = []
    for home, bank in enumerate(models):
        start = 64+8*home
        item = late(bank, samples[home, start:start+32])
        if item["decision"] == "launch":
            age = item["age"]+32
            # Reserve the next eight samples at both other homes.
            if age+8 <= len(bank):
                errors = []
                for other in range(len(models)):
                    obs = samples[other, start+32:start+40]
                    predicted = item["gain"]*models[other][age:age+8, item["source"]]
                    errors.append(float(np.linalg.norm(obs-predicted)/np.linalg.norm(obs)))
                item["errors"] = errors
        if not drive:
            item["correct"] = item["decision"] == "quiet"
        else:
            t, site, gain = drive[0]
            item["correct"] = (item["decision"] == "launch" and item["source"] == site
                               and item["age"] == start+1-t and item["gain"]*gain > 0)
        results.append(item)
    return results


def windows(bank, samples, length, *, allow_early):
    """Enumerate all excerpts independently by projecting on normalized waveforms."""
    offset = length-1 if allow_early else 0
    bank = np.pad(bank, ((offset, 0), (0, 0), (0, 0)))

    def blocks(signal):
        return np.lib.stride_tricks.sliding_window_view(signal, length, axis=0)

    design = blocks(bank).reshape(-1, length*bank.shape[2])
    norm = np.linalg.norm(design, axis=1)
    design = design/np.where(norm == 0., 1., norm)[:, None]
    local = blocks(samples).reshape(len(samples)-length+1, -1)
    # The time index runs fastest within each detector in both arrays.
    for i in range(0, len(local), 16):
        batch = local[i:i+16]
        dots = batch @ design.T
        for obs, products in zip(batch, dots, strict=True):
            if np.max(abs(obs)) < 512:
                yield None
                continue
            k = np.argmax(abs(products))
            gain = products[k]
            products[k] = 0.
            other = np.argmax(abs(products))
            size = np.linalg.norm(obs)
            error = np.linalg.norm(obs-gain*design[k])
            runner = np.linalg.norm(obs-products[other]*design[other])
            if error > .1*size or runner-error <= 2e-9*size:
                yield None
                continue
            age, site = divmod(int(k), bank.shape[1])
            yield int(age-offset), site, int(np.sign(gain)), bool(runner > 3*error)


def sweep(bank, samples, drive):
    """Score only after searching. Preserve the false decisions under each rule."""
    strict = list(windows(bank, samples, 32, allow_early=False))
    extended = list(windows(bank, samples, 32, allow_early=True))
    longer = list(windows(bank, samples, 40, allow_early=True))
    first = drive[0][0]-1 if drive else 0

    def summarize(guesses, start=0):
        wrong = []
        accepted = 0
        for i, decision in enumerate(guesses, start):
            if decision is None:
                continue
            age, site, sign, _ = decision
            accepted += 1
            if not drive or (i+1-age, site, sign) != (
                    drive[0][0], drive[0][1], np.sign(drive[0][2])):
                wrong.append(i+1)
        return dict(total=len(guesses), accepted=accepted, wrong=wrong)

    def reliable(pick):
        return pick if pick is not None and pick[-1] else None

    cautious = [reliable(v) for v in extended]
    retry = [v or (reliable(longer[i]) if i < len(longer) else None)
             for i, v in enumerate(cautious)]
    return dict(pre=summarize(strict[:first]), post=summarize(strict[first:], first),
                extended=summarize(extended), cautious=summarize(cautious), retry=summarize(retry))


def score(models, traces):
    # No seed, launch record or readings from a different station enter listen.
    outputs = []
    for samples, entry in traces:
        local = [listen(bank, row) for bank, row in zip(models, samples, strict=True)]
        one = listen(models[0][:, :, :1], samples[0, :, :1])
        drive = entry["drive"]
        for report in local+[one]:
            if drive:
                t, site, gain = drive[0]
                report["correct"] = (report["decision"] == "launch" and report["opening"] == t
                                     and report["source"] == site and report["gain"]*gain > 0)
            else:
                report["correct"] = report["decision"] == "quiet"
        outputs.append(dict(seed=entry["seed"], reports=local, one=one,
                            undated=compare(models, samples, drive),
                            windows=[sweep(bank, row, drive)
                                     for bank, row in zip(models, samples, strict=True)]))
    return outputs


def directions(faces, matrix):
    """A normalized three-coordinate representation of the first band above the lowest."""
    values, modes = single.spectrum(matrix)
    if not values[0] < values[1] or not values[3] < values[4]:
        raise ValueError("unresolved band")
    axes = modes[:, 1:4].copy()
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    roots = axes[np.bincount(impulse.sides(faces).ravel()) == 5]
    gram = np.sort(roots @ roots.T, axis=1)
    target = np.r_[-1., np.repeat([-1/np.sqrt(5), 1/np.sqrt(5)], 5), 1.]
    return axes, 2*np.arcsin(np.sqrt(values[:5])/2), float(np.max(abs(gram-target)))


def spread(axes, trials):
    """Keep the bearings inferred by each home separate."""
    def singular(points):
        return np.linalg.svd(points, compute_uv=False).tolist() if len(points) else []

    midpoints = []
    for pair in [crests.A, *crests.RELAYS.values()]:
        point = axes[list(pair)].sum(axis=0)
        midpoints.append(point/np.linalg.norm(point))
    sets = []
    for results in zip(*(trial["reports"] for trial in trials), strict=True):
        points = [axes[r["source"]] for r in results if r["decision"] == "launch"]
        sets.append(singular(points))
    return dict(midpoints=singular(midpoints), inferred=sets)


def measure():
    # Calibrate with the original deposited level 3 launch alone.
    log, tape, receipts = receive.both(1804)
    faces = log["faces"]
    matrix, quality = single.fit(faces, tape["rate"])
    stations = banks(faces, matrix)
    trials = score(stations, histories(HERE))
    axes, angles, error = directions(faces, matrix)
    return dict(law="Unison Arc", calibration=receipts, quality=quality, inputs=MANIFEST,
                trials=trials, angles=angles.tolist(), root_error=error, **spread(axes, trials))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(measure(), indent=2, allow_nan=False)+"\n", encoding="utf-8")
