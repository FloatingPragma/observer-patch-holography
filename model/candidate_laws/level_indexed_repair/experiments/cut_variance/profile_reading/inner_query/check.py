"""Read the two source switches from positive prefixes of observer 0's new book."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[1]
sys.path[:0] = [str(CUT / "exterior/free_probe"), str(CUT)]
from read import trace  # noqa: E402
from survey import after_source, book, distances, load  # noqa: E402
from verify import counts  # noqa: E402

MASKS = (0, 4, 8, 12)
DOSES = (1, 2, 4, 8, 16, 32)


def partition(words):
    groups = {}
    for mask, word in words.items():
        groups.setdefault(word, []).append(mask)
    return list(groups.values())


def summarize(words, starts, kind):
    # Prefix length is fixed across the whole menu. A short arm never
    # contributes its termination as a symbol.
    limit = min(map(len, words.values()))
    final = partition({m: word[:limit] for m, word in words.items()})
    stop = next(
        (
            n
            for n in range(1, limit + 1)
            if partition({m: word[:n] for m, word in words.items()}) == final
        ),
        None,
    )
    prefixes = {m: words[m][:stop] if stop else b"" for m in MASKS}
    credits = {
        m: starts[m] + (len(w) if kind == "receipts" else sum(s >= 3 for s in w))
        for m, w in prefixes.items()
    }
    return dict(
        commonLength=limit,
        firstLength=stop,
        classes=final,
        prefixes={m: w.hex() for m, w in prefixes.items()},
        credits=credits,
    )


def examine(seed, trials):
    folder = CUT / "nested_sources" if seed == 1501 else CUT
    data = load(folder / f"books-202-{seed}.json.gz")
    sites = {int(h): row for h, row in data["sites"].items()}
    graph = {h: row["near"] for h, row in sites.items()}
    depth = distances(graph, [0], data["sink"])
    interior = sorted(h for h, d in depth.items() if d <= 3)
    assert len(interior) == 20
    sources = {
        m: book(data["modes"]["location"]["runs"][str(m)]["words"]) for m in MASKS
    }
    if seed == 1501:
        assert (
            len({tuple(src.get(h, b"") for h in interior) for src in sources.values()})
            == 1
        )
    states = {m: after_source(sites, words) for m, words in sources.items()}
    starts = {m: states[m][0]["credit"] for m in MASKS}
    query_words, results = {}, {}
    for dose in DOSES:
        trial = {m: trials[str(m)][str(dose)] for m in MASKS}
        if seed == 1501:
            assert trial[8]["0"] == trial[12]["0"]
        local = {}
        one = {}
        for m, raw in trial.items():
            counts({"words": raw}, states[m], [0] * dose, data["sink"])
            local[m] = bytes(w & 7 for w in book(raw).get(0, b""))
            if dose == 1:
                tickets, _ = trace(states[m], raw, 0, data["sink"])
                one[m] = dict(
                    transfers=len(tickets),
                    exit=tickets[-1]["ticket"][:2],
                    visitedSourceHomes=sorted(
                        {t["ticket"][0] for t in tickets} & {1, 4, 6, 13}
                    ),
                )
        receipts = {m: bytes(s - 3 for s in w if s >= 3) for m, w in local.items()}
        query_words[dose] = dict(receipts=receipts, entries=local)
        results[dose] = {
            k: summarize(words, starts, k) for k, words in query_words[dose].items()
        }
        if one:
            results[dose]["oneFlight"] = one
    return query_words, dict(
        openingCredits=starts, priorityAt0=sites[0]["priority"], doses=results
    )


def assess():
    native = load(HERE / "questions.json.gz")
    obs, results = {}, {}
    assert set(native) == {"1499", "1500", "1501"}
    for seed, trials in sorted(native.items()):
        obs[seed], results[seed] = examine(int(seed), trials)
    transfer = {}
    for channel in ("receipts", "entries"):
        for dose in DOSES:
            s = results["1501"]["doses"][dose][channel]
            if len(s["classes"]) != 4:
                continue
            n = s["firstLength"]
            decoder = {obs["1501"][dose][channel][m][:n]: m for m in MASKS}
            outcomes = {
                seed: {
                    m: decoder.get(w[:n]) if len(w) >= n else None
                    for m, w in words[dose][channel].items()
                }
                for seed, words in obs.items()
            }
            transfer[channel] = dict(dose=dose, length=n, predictions=outcomes)
            break
    # A follow-up after the enrolled four-way decoder failed. Transfer the
    # three-class code at its fixed local credit without matching on outcomes.
    dose = 16
    enrolled = results["1501"]["doses"][dose]["receipts"]
    length = enrolled["firstLength"]
    assert enrolled["classes"] == [[0], [4], [8, 12]] and length == 25
    code = {
        obs["1501"][dose]["receipts"][group[0]][:length]: group
        for group in enrolled["classes"]
    }
    partial = {
        seed: {
            mask: code.get(word[:length])
            for mask, word in runs[dose]["receipts"].items()
        }
        for seed, runs in obs.items()
    }
    # Can two positive receipt dates alone distinguish the measured classes?
    # Select the earliest finishing pair on the calibration prefix.
    train = obs["1501"][dose]["receipts"]
    assert all(
        partition({m: w[i] for m, w in train.items()}) != enrolled["classes"]
        for i in range(length)
    )
    first, last = next(
        (i, j)
        for j in range(length)
        for i in range(j)
        if partition({m: (w[i], w[j]) for m, w in train.items()}) == enrolled["classes"]
    )
    pair = {(train[g[0]][first], train[g[0]][last]): g for g in enrolled["classes"]}
    pairs = {
        seed: {
            m: pair.get((w[first], w[last])) if len(w) > last else None
            for m, w in runs[dose]["receipts"].items()
        }
        for seed, runs in obs.items()
    }
    return dict(
        openings=results,
        transfer=transfer,
        threeClassTransfer=partial,
        selectedReceipts=[first + 1, last + 1],
        twoReceiptTransfer=pairs,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions")
    result = assess()
    report = json.dumps(result, indent=2) + "\n"
    file = HERE / "readings.json"
    if args.record:
        file.write_text(report)
    else:
        assert json.loads(report) == json.loads(file.read_text())
    for seed, summary in result["openings"].items():
        print(
            seed,
            {
                d: [x[k]["classes"] for k in ("receipts", "entries")]
                for d, x in summary["doses"].items()
            },
        )
    print(result["transfer"])


if __name__ == "__main__":
    main()
