"""Count the withheld comparisons again from event rows and collect their receipts."""

from collections import Counter, defaultdict
from pathlib import Path
import json
import sys
from . import contact
from .release import BOOK, SOURCES, settings
from ...unison_return_field.replay import label
from ...unison_tally.meters import require


def counts_for(events):
    counts = Counter()
    for event in events:
        n = len(event["path"])
        prefix = {2: "pairs", 3: "triples"}[n]
        for kind in (prefix, prefix + "_prior") if event["prior"] else (prefix,):
            counts[kind] += 1

            def reaches(model):
                return any(
                    max(a, c) <= min(b, d)
                    for a, b in event["tap"]
                    for c, d in event[model]
                )

            which = {
                (True, True): "both",
                (True, False): "learned",
                (False, True): "label",
                (False, False): "neither",
            }[reaches("learned"), reaches("label")]
            counts[kind + "_" + which] += 1
        r = event.get("flight")
        if not r:
            continue
        counts["eligible"] += 1
        q = r["chosen"]
        counts["issued" if q is not None else "direction_tie"] += 1
        if "far" not in r:
            counts["ambiguous_mark"] += 1
            continue
        hit = r["far"]
        counts["far" if hit else "back"] += 1
        if q is not None:
            counts["landing" if q == hit else "miss"] += 1
        for i, k in enumerate(("learned", "label", "ordinary")):
            pred = r["directions"][i]
            if pred is not None:
                counts[k + ("_right" if pred == hit else "_wrong")] += 1
        learned, label, ordinary = r["directions"]
        for model, other in (("vs_label", label), ("vs_ordinary", ordinary)):
            if learned is not None and other is not None and learned != other:
                counts[model + ("_won" if other != hit else "_lost")] += 1
        if "observed" not in r:
            counts["mixed"] += 1
            continue

        def overlap(x, y):
            return max(x[0], y[0]) <= min(x[1], y[1])

        valid = all(
            overlap(x, y)
            for x, y in zip(r["observed"], r["forecasts"][hit], strict=True)
        )
        counts["impact" if valid else "bad_impact"] += 1
        if valid and q == hit:
            counts["joint"] += 1
        if "weight" not in r:
            counts["weight_tie"] += 1
            continue
        same = overlap(r["phase"], r["weight"])
        counts["weight" if same else "bad_weight"] += 1
        if valid and q == hit and same:
            counts["complete"] += 1
            counts["complete_prior"] += int(event["prior"])
    return counts


def summarize(results, book=BOOK):
    training = results[0]["training"]
    by_run = {}
    for result in results:
        require(training == result["training"], "calibration changed")
        for key, row in result["cases"].items():
            require(key not in by_run, "duplicated case")
            by_run[key] = row

    totals = defaultdict(Counter)
    receipts = {}
    diagnostic = defaultdict(Counter)
    for level, seed in book:
        for law in SOURCES:
            for hand in ("spindle", "loom"):
                parent = f"{law}/{hand}"
                for spec in settings(level, seed):
                    k = parent + "/" + label(spec)
                    row = by_run.pop(k)
                    stamp = receipts.setdefault(f"{parent}/{seed}", row["manifest"])
                    require(row["manifest"] == stamp, "manifest mismatch")
                    counters = Counter(row["counts"])
                    expected = counts_for(row["events"])
                    exempt = {
                        "no_next",
                        "crowded",
                        "controlled",
                        "no_clock",
                        "no_launch",
                        "no_impact",
                    }
                    cuts = sum(counters[x] for x in exempt)
                    require(
                        cuts + counters["eligible"] == counters["triples"],
                        "denominator",
                    )
                    for x in set(counters) | set(expected):
                        if x not in exempt:
                            require(
                                counters[x] == expected[x], "recount " + k + "/" + x
                            )
                    key = parent + "/" + spec["arm"]
                    totals[key].update(counters)
                    for suffix, prior in (("/all", False), ("/prior", True)):
                        one, _ = contact.separately(row["events"], prior)
                        diagnostic[key + suffix].update(one)
    require(not by_run, "unexpected case")
    return dict(
        training={k: v for k, v in training.items() if k != "records"},
        manifests=receipts,
        counts=dict(totals),
        separate=dict(diagnostic),
    )


if __name__ == "__main__":
    results = [json.loads(Path(f).read_text(encoding="utf-8")) for f in sys.argv[1:]]
    print(json.dumps(summarize(results), indent=2, sort_keys=True, allow_nan=False))
