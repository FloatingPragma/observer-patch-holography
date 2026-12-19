"""Recover Arc signals on other settlements after one ordinary pulse calibration."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from ... import crests, radar, transit
from . import archive, flight, impulse, messages, ranging


def fit(faces, bundle):
    """Use only the delivered rate column, drive and addresses, without a quiet twin."""
    source = faces[0][0]
    drive = bundle[..., 3]
    if np.count_nonzero(drive) != 1 or drive[0, source] <= 0:
        raise ValueError("one positive opening launch required")
    matrix, quality = impulse.identify(faces, bundle[..., 1]/drive[0, source])
    return (matrix+matrix.T)/2, quality


def spectrum(matrix):
    values, modes = eigh(matrix.toarray())
    if values[0] <= 0 or values[-1] >= 4:
        raise ValueError("response outside the oscillatory band")
    return values, modes


def filter_coefficients(top):
    """Monic minimax second difference over the fitted band [0, top]."""
    if not 0 < top < 4:
        raise ValueError("unresolved upper frequency")
    return np.array([1., top/2-2, 1.])


def listen(values, own, incoming, taps):
    """Apply the same causal filter to the two measured rates and both kernels."""
    def filtered(x):
        return np.convolve(x, taps)[:len(x)]

    data = values.copy()
    for i in range(2):
        data[:, i, 0] = filtered(values[:, i, 0])
    return messages.decode(data, filtered(own), filtered(incoming))


def read_series(bank, samples, taps):
    """Keep local decisions separate until the comparison of the two records."""
    outputs = []
    for role, gain in enumerate((radar.BACK, radar.OUT)):
        local = samples[:, 2*role:2*role+2]
        model = bank[:, role]
        own = model[:, 0, role+1]-model[:, 1, role+1]
        incoming = gain*(model[:, 0, 2-role]-model[:, 1, 2-role])
        read = listen(local, own, incoming, taps)
        raw = messages.decode(local, own, incoming)
        if not np.isin(local[:, 0, 1], [0., radar.OUT if role == 0 else radar.BACK]).all():
            raise ValueError("unexpected emission strength")
        sent = (np.flatnonzero(local[:, 0, 1])+1).tolist()
        pilot = model[:, :, 0]
        clocks = messages.dates(local, pilot, read["hits"])
        launch = messages.dates(local, pilot, [x-1 for x in sent])
        outputs.append(dict(read=read, raw=raw["hits"], sent=sent, clocks=clocks, launch=launch))

    for role, output in enumerate(outputs):
        read = output["read"]
        delay = read["delay"]
        expected = [n+delay for n in outputs[1-role]["sent"] if n+delay <= len(samples)]
        output["match"] = read["hits"] == expected
        output["raw_extra"] = sorted(set(output.pop("raw"))-set(expected))
    return outputs


def series_score(bank, histories, taps):
    rows = []
    for name, record, samples in histories:
        pair = read_series(bank, samples, taps)
        results = []
        for output in pair:
            read = output["read"]
            dates = [v["age"] for v in output["clocks"]]
            sent = [v["age"] for v in output["launch"]]
            # Dates are checked only after both shape matches. The pilot opens at 97.
            valid = (dates == [x-96 for x in read["hits"]]
                     and sent == [x-97 for x in output["sent"]])
            results.append(dict(hits=read["hits"], correct=output["match"], ages=valid,
                                error=float(read["peak_error"]), threshold=read["threshold"],
                                extras=len(output["raw_extra"]), first=output["raw_extra"][:1]))
        rows.append(dict(name=name, active=record["receipts"]["home"]["active_sha256"],
                         writes=len(samples), home=results[0], relay=results[1]))
    return rows


def placements(matrix, faces, *, locate):
    """The detector sees its own pilot and ping before station records are compared."""
    raw = crests.RESULT.read_bytes()
    if sha256(raw).hexdigest() != ranging.ARCHIVE:
        raise ValueError("unknown placement records")
    book = json.loads(raw)
    source = faces[0][0]
    pair = crests.A
    if set(faces[0]) != {source, *pair}:
        raise ValueError("different antenna")
    response, local = ranging.templates(matrix, source, pair)
    edges = impulse.sides(faces)

    def private(record, ping):
        rates = ranging.trace(record, pair)
        clean = ranging.subtract(rates, local, ping)
        return rates, clean, ranging.first_return(clean)

    quiet = private(book["silent"], False)
    disabled = private(book["disabled"], True)
    trials = [private(row, True) for row in book["live"]]
    result = dict(quiet=quiet[2], disabled=disabled[2],
                  background=float(np.max(abs(np.diff(disabled[1], axis=1)))),
                  crests=[t[2] for t in trials])
    if not locate:
        return result

    checked = []
    for rates, clean, crest in trials:
        picks = []
        if crest is not None:
            for offset in (1, 32):
                cut = crest+offset
                if cut > len(clean):
                    continue
                pick = ranging.locate(response, clean[:cut], edges)
                best = pick["estimate"]
                if best is None:
                    picks.append(None)
                    continue
                row = dict(opening=best["opening"], edge=best["edge"], margin=pick["margin"])
                if cut < len(clean):
                    predicted = ranging.predict(response, pick, len(clean))
                    row["error"] = float(np.linalg.norm((clean-predicted)[cut:])/np.linalg.norm(clean[cut:]))
                picks.append(row)
        checked.append(picks)

    pilot = np.zeros(matrix.shape[0])
    pilot[source] = 1.
    common = impulse.propagate(matrix, pilot, ranging.LENGTH)
    answers = []
    for (home, sites), record, picks, trial in zip(
            crests.RELAYS.items(), book["live"], checked, trials, strict=True):
        first, second = record["receipts"]
        if (first["active_sha256"] != second["active_sha256"]
                or [first["receiver"], second["receiver"]] != [0, home]
                or not set(sites) <= set(faces[home])):
            raise ValueError("invalid reciprocal comparison")
        relay_rates = ranging.trace(record, sites)
        event = transit.mark(relay_rates[:, 0]-relay_rates[:, 1], crests.THRESHOLD)
        if event is None:
            raise ValueError("missing relay decision")
        start = event[0]+1
        if [tuple(v) for v in record["shots"] if v[1] in sites] != sorted(
                crests.drives(start, sites, crests.BACK)):
            raise ValueError("relay launch differs from trigger")
        for pick in picks:
            if pick is not None:
                pick["correct"] = pick["opening"] == start+1 and pick["edge"] == list(sites)
        rates, _, crest = trial
        a = common[:, pair].mean(axis=1)
        b = common[:, sites].mean(axis=1)
        clocks = [ranging.in_time(rates, a, crests.EMIT)["age"],
                  ranging.in_time(relay_rates, b, start)["age"],
                  None if crest is None else ranging.in_time(rates, a, crest+1)["age"]]
        answers.append(dict(home=home, ages=clocks, picks=picks))
    return dict(**result, answers=answers)


def replay(root):
    histories = None
    references = None
    results = []
    for level, seed in archive.RUNS:
        if level != 3:
            continue
        faces, bundle, _, info = flight.delivery(root, level, seed)
        if histories is None:
            references = faces
            histories = list(messages.histories(faces))
        if not np.array_equal(faces, references):
            raise ValueError("different address books")
        matrix, quality = fit(faces, bundle)
        short, _ = fit(faces, bundle[:24])
        values, _ = spectrum(matrix)
        taps = filter_coefficients(values[-1])
        bank = messages.templates(matrix, faces)
        results.append(dict(calibration=info, fit=quality, taps=taps.tolist(),
                            short=placements(short, faces, locate=False),
                            full=placements(matrix, faces, locate=True),
                            messages=series_score(bank, histories, taps)))
    return dict(law="Unison Arc", release=archive.PULSE, placements=ranging.ARCHIVE,
                series=messages.SERIES, repeats=messages.REPEATS, results=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(replay(args.archive), indent=2, allow_nan=False)
                           +"\n", encoding="utf-8")
