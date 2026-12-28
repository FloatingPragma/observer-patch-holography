"""Recover absolute first-issue stamps from the archived local books, then blind-score them."""

from collections import Counter
from pathlib import Path
import argparse
import gzip
import json

HERE = Path(__file__).resolve().parent
FILES = ("books", "held", "doses", "more", "shifted", "bystanders", "turn")


def exposures():
    for stem in FILES:
        obs = json.loads(gzip.decompress((HERE / (stem + ".json.gz")).read_bytes()))
        sites = obs["sites"]
        assert len(sites) == 85 and set(sites) <= set(obs["parked"])
        for label, trial in obs["cases"].items():
            stages = (
                trial
                if isinstance(trial, list)
                else [*trial["stages"], trial["task"], trial["noise"], trial["probe"]]
            )
            yield stem + "/" + label, sites, [x for x in stages[:-1] if x], stages[-1]


def stamp(u, before, probe):
    # The exposing instrument reveals absolute dates. It never reads the grant lists.
    previous = b"".join(bytes.fromhex(e["books"].get(str(u), "")) for e in before)
    current = bytes.fromhex(probe["books"][str(u)])
    m = next(i for i, w in enumerate(current) if w % 8 < 3)
    absolute = previous + current[:m]
    return [len(absolute) + 1, sum(w % 8 >= 3 for w in absolute), m]


def collect():
    return {
        key: {str(u): stamp(u, before, probe) for u in sites}
        for key, sites, before, probe in exposures()
    }


def decode(triples):
    return {u: r - 1 - 2 * c + m for u, (r, c, m) in triples.items()}


def ambiguity(dates, predictions):
    results = {}
    for omit, name in enumerate(("entry", "credit", "earlyReceipts")):
        groups = {}
        for key, stations in sorted(dates.items()):
            for u, triple in sorted(stations.items()):
                visible = (u, *(x for j, x in enumerate(triple) if j != omit))
                options = groups.setdefault(visible, {})
                options.setdefault(predictions[key][u], dict(key=key, date=triple))
        bad = [(k, v) for k, v in groups.items() if len(v) > 1]
        assert bad
        example, values = bad[0]
        results[name] = dict(
            ambiguousInputs=len(bad), visible=example, alternatives=values
        )
    return results


def score(dates):
    # Freeze all predictions before looking at independent funding records.
    predictions = {k: decode(v) for k, v in dates.items()}
    assert len(predictions) == 508
    stats = Counter()
    forecast = Counter()
    examples = {}
    for key, sites, before, probe in exposures():
        actual = Counter(u for event in before for u in event["grants"])
        assert Counter(probe["grants"]) == Counter(sites)
        for u in sites:
            r, c, m = dates[key][str(u)]
            guess = predictions[key][str(u)]
            assert guess == actual[u]
            forecast[guess] += 1
            stats["matches"] += 1
            # The first fresh debit has relative position m+1, credit m.
            stats["relativeDateFailures"] += int((m + 1) - 1 - 2 * m + m != guess)
            stats["omitEarlyReceiptsFailures"] += int(r - 1 - 2 * c != guess)
            if (
                key.startswith("turn/0/")
                and "/0/3/" in key
                and u in (32676866, 33358336, 32670725, 32670721)
            ):
                examples.setdefault(key, {})[u] = dict(date=[r, c, m], funding=guess)
    assert stats["matches"] == 85 * 508 and stats["relativeDateFailures"] > 0
    return dict(
        exposures=len(dates),
        totals=dict(stats),
        counts=sorted(forecast.items()),
        threeGrantExamples=examples,
        withheld=ambiguity(dates, predictions),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    stamps = HERE / "dates.json.gz"
    report = HERE / "dates.json"
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    if args.write and not stamps.exists():
        stamps.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(stamps.read_bytes()) == raw
    result = score(json.loads(gzip.decompress(stamps.read_bytes())))
    text = json.dumps(result, sort_keys=True, indent=2) + "\n"
    if args.write:
        report.write_text(text)
    assert report.read_text() == text
    print(result["totals"], result["counts"])
