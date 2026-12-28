"""Infer a hidden single grant using only ordinary post-collection probe directions."""

import argparse
import json

from read import HERE, data


def predict(source, opening_doors, neighbours):
    hands = dict(opening_doors)
    site = source
    path = []
    while site in hands:
        door = hands[site]
        path.append((site, door))
        hands[site] = (door + 1) % 3
        site = neighbours[site][door]
    return hands, path


def infer(opening, measured, neighbours):
    forecasts = {
        source: predict(source, opening, neighbours)
        for source in [None, *sorted(opening)]
    }
    matches = [s for s, (final, _) in forecasts.items() if final == measured]
    if len(matches) != 1:
        return dict(possibleSources=matches)
    winner = matches[0]
    singles = {
        u: sum(final[u] == measured[u] for final, _ in forecasts.values())
        for u in opening
    }
    witnesses = [u for u in sorted(opening) if singles[u] == 1]
    return dict(
        possibleSources=matches,
        predictedPath=forecasts[winner][1],
        alternativesWithOneDetector=singles,
        distinguishingStations=witnesses,
        sidesAtTheseStations=[measured[u] for u in witnesses],
    )


def readout():
    native = json.loads((HERE / "probes.json").read_text())
    cohort = next(
        c for c in data(HERE / "books.json.gz") if c["seed"] == native["seed"]
    )
    neighbours = {int(u): b["near"] for u, b in cohort["opening"].items()}
    decoded = []
    for probe in native["exposures"]:
        rows = probe["stations"]
        opening = {r["site"]: r["reference"]["side"] for r in rows}
        final = {r["site"]: r["exposed"]["side"] for r in rows}
        decoded.append(infer(opening, final, neighbours))
    # Unblind only after classifying every possible single source and a blank.
    held = json.loads((HERE / "readings.json").read_text())["calibratedCharts"]
    for prediction, trial in zip(decoded, held, strict=True):
        assert trial["source"] in prediction["possibleSources"]
        if len(prediction["possibleSources"]) == 1:
            assert prediction["predictedPath"] == [
                tuple(e[:2]) for e in trial["causalCurrent"]
            ]
    return decoded


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    opt = cli.parse_args()
    rows = readout()
    raw = json.dumps(rows, indent=2) + "\n"
    target = HERE / "sources.json"
    if opt.record:
        target.write_text(raw)
    assert target.read_text() == raw
    for r in rows:
        print(r["possibleSources"], r.get("distinguishingStations"))
