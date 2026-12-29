"""How much of the source choice survives in the two callers' complete records?"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "read.py"))
source, lab, free = reader["source"], reader["lab"], reader["FREE"]
HOMES = (9, 11, 2, 18, 22)
MODES = ("quiet", "pass", "immediate", "wait")


def recorded(sites, raw_words):
    # Process both sides to recover ticket identity, then discard every entry
    # outside the five enrolled journals. Keep absolute local stamps.
    words = source["book"](raw_words)
    rows = lab["incidence"](sites, words)[0]
    views = defaultdict(list)
    for row in rows:
        if row[0] in HOMES:
            views[row[0]].append(tuple(row[1:]))
    return {home: tuple(views[home]) for home in HOMES}


def read(seed):
    calls = lab["load"](HERE / f"books-{seed}.json.gz")
    flights = lab["load"](
        free / ("held-books.json.gz" if seed == 1503 else "books.json.gz")
    )
    archive = source["source_archive"](seed)
    cold = {int(h): data for h, data in archive["sites"].items()}
    all_views = []
    for mask in range(16):
        prep = archive["modes"]["location"]["runs"][str(mask)]["words"]
        shots = flights[f"{seed}/{mask}"]["flights"]
        assert len(shots) == 64
        # All of these segments continue from the same cold bank. Keeping local
        # order needs no intermediate grant number or simulator timestamp.
        words = defaultdict(str)
        for segment in [prep, *shots]:
            for home, word in segment.items():
                words[home] += word
        past = recorded(cold, words)
        sites, sign = reader["after_flights"](seed, mask, shots)
        assert sign == mask.bit_count() % 2
        ends = {}
        for caller in (9, 11):
            for mode in MODES:
                arm = calls[f"{mask}/{caller}"][mode]
                with_grants = recorded(sites, arm["words"])
                for home in HOMES:
                    ends[caller, mode, home] = (
                        with_grants[home],
                        arm["grantsAtVersion"].get(str(home)),
                    )
        all_views.append((past, ends))

    def classify(homes, include_past):
        observed = []
        for past, ends in all_views:
            before = tuple(past[h] for h in homes) if include_past else ()
            after = tuple(
                ends[c, mode, h] for c in (9, 11) for mode in MODES for h in homes
            )
            observed.append((before, after))
        groups = defaultdict(list)
        for mask, view in enumerate(observed):
            groups[view].append(mask)
        common = 0
        for masks in groups.values():
            parities = Counter(m.bit_count() % 2 for m in masks)
            common += min(parities[0], parities[1])
        return dict(
            identicalAdjacentPairs=[
                m for m in range(0, 16, 2) if observed[m] == observed[m + 1]
            ],
            maximumCorrectOf16=16 - common,
            equalRecordClasses=list(groups.values()),
        )

    return {
        phase: {
            "+".join(map(str, homes)): classify(homes, include_past)
            for homes in (
                (9,),
                (11,),
                (9, 11),
                (9, 11, 18, 22),
                (2,),
                (9, 11, 2, 18, 22),
            )
        }
        for phase, include_past in (("calls", False), ("withPreparation", True))
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    results = {s: read(s) for s in (1502, 1503)}
    for panel in results.values():
        endpoints = panel["calls"]["9+11"]
        assert endpoints["identicalAdjacentPairs"] == list(range(0, 16, 2))
        assert endpoints["maximumCorrectOf16"] == 8
        assert panel["withPreparation"]["9"]["maximumCorrectOf16"] == 16
    data = json.dumps(results, indent=2) + "\n"
    path = HERE / "local-comparisons.json"
    if args.record:
        path.write_text(data)
    assert path.read_text() == data
    for seed, phases in results.items():
        print(
            seed,
            {
                phase: {k: v["maximumCorrectOf16"] for k, v in comparisons.items()}
                for phase, comparisons in phases.items()
            },
        )
