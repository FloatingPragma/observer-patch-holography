"""Recover exact upfront prices by clearance using paid receipts and finite dose bounds."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[2]
MATERIAL = HERE.parents[1] / "material_probe"
sys.path.insert(0, str(MATERIAL))
from read_probe import MASKS, after_source, book, load, transfers  # noqa: E402

DOORS = (43, 95, 45)
SEEDS = (1500, 1501)


def archive(seed):
    source = (
        CUT if seed == 1500 else CUT / "nested_sources"
    ) / f"books-202-{seed}.json.gz"
    return (
        load(source),
        load(MATERIAL / f"paired-{seed}.json.gz"),
        load(HERE.parent / "tasks.json.gz")[str(seed)],
    )


def decode_arm(original, raw, task, mask):
    sites = {int(h): row for h, row in original["sites"].items()}
    state = after_source(
        sites, book(original["modes"]["location"]["runs"][mask]["words"])
    )
    words = book(raw["11+10"])
    incoming = transfers(words, state, 45, 66)
    outgoing = [transfers(words, state, 66, h) for h in DOORS]
    result = {}
    for rank in (8, 9):
        k = str(rank)
        cut = incoming[rank - 1]
        assert task[k]["batch"] == [45] and cut[4] == task[k]["receipt"]
        suffixes = [[r for r in train if r[1] > cut[3]] for train in outgoing]
        # A paid credit is one receipt. Later issues in that same credit are eligible.
        assert all(row[2] >= cut[4] for rows in suffixes for row in rows)
        immediate = []
        for target in DOORS:
            first = next(
                (d, c)
                for d, run in enumerate(task[k]["taskRuns"])
                for c in run
                if c["to"] == target
            )
            dose, contact = first
            assert contact["issue"] == cut[4]
            # Same local payment, regardless of dose or waiting.
            candidates = [r[0] for r in outgoing[DOORS.index(target)] if r[1] <= cut[3]]
            expected = (
                candidates or [state[66]["sent"][state[66]["near"].index(target)]]
            )[-1] + 1
            assert contact["ticket"] == [66, state[66]["near"].index(target), expected]
            if suffixes[DOORS.index(target)]:
                assert suffixes[DOORS.index(target)][0][0] == expected
            immediate.append(dose)
        bounds = [[0, 0] if rows else [1, d] for rows, d in zip(suffixes, immediate)]
        assert all(low <= high for low, high in bounds)
        result[k] = dict(
            cut=cut,
            zeroDosePostCut=[len(rows) for rows in suffixes],
            zeroDoseFirst=[rows[0] if rows else None for rows in suffixes],
            immediate=immediate,
            bounds=bounds,
        )
    return result


def complete(seed, forks):
    original, paired, tasks = archive(seed)
    out = {}
    for mask in MASKS:
        m = str(mask)
        ranks = decode_arm(original, paired[m], tasks[m], m)
        out[m] = ranks
        for k, gate in ranks.items():
            ambiguous = any(low < high for low, high in gate["bounds"])
            if not ambiguous:
                gate["price"] = [low for low, _ in gate["bounds"]]
                continue
            assert k == "9"
            branch = forks[m]
            state = {int(h): data for h, data in branch["opening"].items()}
            assert state[66]["credit"] == gate["cut"][4]
            assert state[66]["credit"] + state[66]["debit"] == gate["cut"][3]
            trials = {}
            for d in ("0", "1", "2"):
                words = book(branch["words"][d])
                trains = [transfers(words, state, 66, target) for target in DOORS]
                assert sum(map(len, trains)) == sum((w & 7) < 3 for w in words[66])
                first = [t[0] if t else None for t in trains]
                for idx, row in enumerate(first):
                    if row:
                        target = DOORS[idx]
                        assert (
                            row[0]
                            == state[66]["sent"][state[66]["near"].index(target)] + 1
                        )
                if d == "0":
                    assert first == gate["zeroDoseFirst"]
                if d == "1":
                    returned = transfers(words, state, 95, 66)[0]
                    begin, end = first[1], first[2]
                    assert (
                        begin[3] < returned[1]
                    )  # 95 receives from 66 before issuing back
                    assert begin[1] + 1 == returned[3] == end[1] - 1
                    assert returned[4] == end[2] == begin[2] + 1
                    assert first[0][1] == begin[1] - 1 == gate["cut"][3] + 1
                    gate["oneGrantReturn95to66"] = returned
                trials[d] = first
            gate["price"] = [
                next(int(d) for d in trials if trials[d][i]) for i in range(len(DOORS))
            ]
            assert all(
                low <= p <= high
                for (low, high), p in zip(gate["bounds"], gate["price"])
            )
            gate["fundedFirst"] = trials
    assert set(forks) == {m for m, rs in out.items() if "fundedFirst" in rs["9"]}
    assert all(a["8"]["price"] == [0, 0, 0] for a in out.values())
    free = {m for m, a in out.items() if a["9"]["price"] == [0, 0, 0]}
    assert free == ({"11", "15"} if seed == 1500 else {"6", "7", "14", "15"})
    assert all(a["9"]["price"] == [0, 1, 1] for m, a in out.items() if m not in free)
    for rank in ("8", "9"):
        distributions = [
            Counter(
                tuple(a[rank]["price"])
                for m, a in out.items()
                if (int(m) & 13).bit_count() % 2 == parity
            )
            for parity in (0, 1)
        ]
        assert distributions[0] == distributions[1]
    joint_histograms = [
        Counter(
            tuple(tuple(arm[k]["price"]) for k in ("8", "9"))
            for m, arm in out.items()
            if (int(m) & 13).bit_count() % 2 == parity
        )
        for parity in (0, 1)
    ]
    assert joint_histograms[0] == joint_histograms[1]
    if seed == 1500:
        assert joint_histograms[0] == {
            ((0, 0, 0), (0, 0, 0)): 1,
            ((0, 0, 0), (0, 1, 1)): 3,
        }
        a, b = (out[m]["9"] for m in ("11", "2"))
        assert a["cut"][4] == 1965 and b["cut"][4] == 1967
        assert (
            a["zeroDoseFirst"][0]
            == b["zeroDoseFirst"][0]
            == [657, 3937, 1967, 3942, 1970]
        )
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification uses assertions")
    forks = load(HERE / "funded.json.gz")
    result = {str(seed): complete(seed, forks[str(seed)]) for seed in SEEDS}
    reduced = [
        a < b
        for arms in result.values()
        for ranks in arms.values()
        for gate in ranks.values()
        for a, b in zip(gate["price"], gate["immediate"])
    ]
    assert len(reduced) == 96 and sum(reduced) == 54
    path = HERE / "prices.json"
    raw = json.dumps(result, separators=(",", ":")) + "\n"
    if args.record:
        path.write_text(raw)
    else:
        assert path.read_text() == raw
    for seed, arms in result.items():
        print(
            seed,
            {
                k: Counter(tuple(a[k]["price"]) for a in arms.values())
                for k in ("8", "9")
            },
        )
