"""Decode consecutive messages at homes 0 and 15 on the archived Arc series."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .... import candidate, observer, versions
from ... import radar, receive, repeat, series
from . import impulse, ranging

SERIES = "0544b2e4e0e866b981848cef6cc0ac3b320ff4704310899ee4fd67d2e7bcb27f"
REPEATS = "b5eff0f4530543c8902ed595118e97076fc2b88cdfdb7389651c9d4788c94352"
HORIZON = 1024
EXCERPTS = Path(__file__).with_name("replies.npz")
SAMPLES = "112ef6433589aef68a845259f5dfc00aedcf453dee3eed5baf2fa408062176a8"


def digest(samples):
    return sha256(samples.astype("<f8").tobytes()).hexdigest()


def deposit(module, expected):
    data = Path(module.__file__).with_suffix(".json").read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError("unrecognized historical measurements")
    return json.loads(data)


def delivered(log, raw, book, expected):
    versions.audit(log, raw, book)
    first, relay = (observer.delivered(log, raw, book, who, corner_bundle=True)
                    for who in (0, radar.B))
    if (dict(home=first[3], relay=relay[3]) != expected
            or first[3]["active_sha256"] != relay[3]["active_sha256"]
            or {0, 2}.issubset(first[0]["final_loads"])):
        raise ValueError("different series or receivers")
    return first[0], first[1]["rate"]


def corners(faces):
    return np.r_[faces[0][1:], faces[radar.B][:2]]


def extract(faces, log, bundle):
    if not np.array_equal(faces, log["faces"]) or len(bundle) > HORIZON:
        raise ValueError("different addresses or horizon")
    return bundle[:, corners(faces)][:, :, [1, 3]]


def attempts():
    for record in deposit(repeat, REPEATS)["attempts"]:
        yield str(record["seed"]), record


def restore(faces, output):
    """Write a portable extract only when both historical receipts match exactly."""
    data = {}
    for name, record in attempts():
        replay = candidate.simulate(3, record["seed"], meter=series.Series())
        data[name] = extract(faces, *delivered(*replay, record["receipts"]))
    np.savez_compressed(output, **data)


def histories(faces, path=EXCERPTS):
    records = deposit(series, SERIES)
    log, tape, home = receive.load(series.SEED, folder=series.DIRECTORY)
    if dict(home=home, relay=receive.load(
            series.SEED, radar.B, folder=series.DIRECTORY)[2]) != records["active"]["receipts"]:
        raise ValueError("wrong active series")
    yield "active", records["active"], extract(faces, log, tape["rate"])
    muted = records["muted"]
    yield "muted", muted, extract(faces, *delivered(*series.muted_record(), muted["receipts"]))
    with np.load(path, allow_pickle=False) as data:
        rows = [(name, record, data[name]) for name, record in attempts()]
    digests = "".join(digest(x) for _, _, x in rows)
    if sha256(digests.encode("ascii")).hexdigest() != SAMPLES:
        raise ValueError("changed detector readings")
    for name, record, samples in rows:
        if samples.shape != (record["duration"], 4, 2):
            raise ValueError("missing series reports")
        yield name, record, samples


def templates(matrix, faces):
    src, i, j = faces[0]
    a, b = faces[radar.B][:2]
    basis = np.zeros((matrix.shape[0], 3))
    basis[src, 0] = basis[i, 1] = basis[a, 2] = 1.
    basis[j, 1] = basis[b, 2] = -1.
    waves = impulse.propagate(matrix, basis, HORIZON)
    return waves[:, [i, j, a, b]].reshape(HORIZON, 2, 2, 3)


def decode(values, own, incoming, threshold=None):
    """One local differential trace, known outgoing openings and two kernels."""
    if len(values) > len(own) or len(values) > len(incoming):
        raise ValueError("expired calibration")
    if (values.shape != (len(values), 2, 2) or not len(values)
            or not all(np.isfinite(v).all() for v in (values, own, incoming))):
        raise ValueError("expected finite pairs of rates and drives")
    response = np.flatnonzero(incoming != 0)
    if not len(response) or incoming[response[0]] <= 0:
        raise ValueError("missing positive leading response")
    if threshold is None:
        threshold = incoming[response[0]] / 2
    strong = np.flatnonzero(abs(incoming) >= threshold)
    if not len(strong):
        raise ValueError("no crossing possible")
    delay = int(strong[0])
    residual = values[:, 0, 0] - values[:, 1, 0]
    if not np.array_equal(values[:, 0, 1], -values[:, 1, 1]):
        raise ValueError("unpaired emissions")
    residual -= np.convolve(values[:, 0, 1], own)[:len(values)]
    hits = []
    for t in range(len(values)):
        if abs(residual[t]) >= threshold:
            if t < delay:
                raise ValueError("premature crossing")
            hits.append(t+1)
            start = t-delay
            residual[start:] -= incoming[:len(values)-start]
    return dict(delay=delay, threshold=float(threshold), hits=hits,
                peak_error=float(np.max(abs(residual))))


def dates(pair, trace, writes):
    reference = trace.mean(axis=1)
    ages = []
    for write in writes:
        if write < ranging.SAMPLES:
            raise ValueError("incomplete clock window")
        ages.append(ranging.in_time(pair[:, :, 0], reference, write))
    return ages


def compare(templates, bundle, booking):
    data = []
    for role, name, gain, old in (
            (0, "back", radar.BACK, radar.RETURN),
            (1, "receive", radar.OUT, radar.TRIGGER)):
        local = bundle[:, 2*role:2*role+2]
        model = templates[:, role]
        own = model[:, 0, role+1] - model[:, 1, role+1]
        other = model[:, 0, 2-role] - model[:, 1, 2-role]
        result = decode(local, own, gain*other)
        earlier = decode(local, own, gain*other, old)
        amplitude = radar.OUT if role == 0 else radar.BACK
        if not np.isin(local[:, 0, 1], [0., amplitude]).all():
            raise ValueError("unexpected outgoing dipole")
        sent = (np.flatnonzero(local[:, 0, 1])+1).tolist()
        prior = booking.get(name)
        data.append(dict(**result, sent=sent, previous_count=None if prior is None else len(prior),
                         previous_extra=None if prior is None else prior[5:6], old_threshold_hits=earlier["hits"],
                         clock=dates(local, model[:, :, 0], result["hits"]),
                         launch_clock=dates(local, model[:, :, 0], [t-1 for t in sent])))
    for role, target in enumerate(data):
        expected = [n+target["delay"] for n in data[1-role]["sent"] if n+target["delay"] <= len(bundle)]
        target["matches"] = target["hits"] == expected
    return dict(active=booking["receipts"]["home"]["active_sha256"], writes=len(bundle),
                samples_sha256=digest(bundle),
                home=data[0], relay=data[1])


def replay(faces, rates, path=EXCERPTS):
    matrix, _ = impulse.identify(faces, rates)
    bank = templates(matrix, faces)
    return {name: compare(bank, bundle, record)
            for name, record, bundle in histories(faces, path)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--restore", type=Path, help="rebuild excerpts from all eight exact replays")
    args = parser.parse_args()
    faces, rates, training = impulse.paired(args.archive, 3, 1804)
    if args.restore:
        restore(faces, args.restore)
    output = dict(law="Unison Arc", training=training, series=SERIES, repeats=REPEATS,
                  bookings=replay(faces, rates[:24], args.restore or EXCERPTS))
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False)
                           + "\n", encoding="utf-8")
