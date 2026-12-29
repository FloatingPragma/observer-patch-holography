"""Recover the two unseen admissions from completed exits and local door remainders."""

from argparse import ArgumentParser
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def meter(survey):
    base = run_path(str(survey / "limit.py"))
    source = run_path(str(HERE.parent / "read.py"))
    _, sites, cuts, gates, *_ = next(
        r for r in base["survey"]["cases"]() if r[0] == "1500/10/annulus"
    )
    homes, ix, det, columns, _ = source["response"](sites, cuts, gates, base["solve"])
    # Three specified neighbouring values fix the centre by harmonicity.
    points = [v for h in (4, 43) for v in sites[h]["near"]]
    rows = [[col[ix[v]] for col in columns] for v in points]
    selected = source["pivots"](rows)
    assert len(selected) == 6
    data = [[F(r[j], det) for j in selected] + [F(i // 3)] for i, r in enumerate(rows)]
    for j in range(6):
        k = next(k for k in range(j, 6) if data[k][j])
        data[j], data[k] = data[k], data[j]
        data[j] = [v / data[j][j] for v in data[j]]
        for k in range(6):
            if k != j:
                factor = data[k][j]
                data[k] = [
                    a - factor * b for a, b in zip(data[k], data[j], strict=True)
                ]
    selected_gains = {gates[j]: row[-1] for j, row in zip(selected, data, strict=True)}
    value = {g: selected_gains.get(g, F(0)) for g in gates}
    for h in homes:
        value[h] = (
            sum(value[g] * col[ix[h]] for g, col in zip(gates, columns, strict=True))
            / det
        )
    assert all(3 * value[h] == sum(value[v] for v in sites[h]["near"]) for h in homes)
    for h, target in ((4, 0), (43, 1)):
        assert all(value[v] == target for v in (h, *sites[h]["near"]))
    return sites, homes, gates, value


def readout(words, sites, homes, gates, value):
    assert "4" not in words and "43" not in words
    counts = {}
    for g in gates:
        tape = bytes.fromhex(words.get(str(g), ""))
        assert all(
            3 <= b % 8 <= 5 and sites[g]["priority"][b % 8 - 3] in homes for b in tape
        )
        counts[g] = len(tape)
    corrections = {}
    states = {}
    for h in homes:
        if h in (4, 43):
            continue
        slots = [b % 8 for b in bytes.fromhex(words.get(str(h), "")) if b % 8 < 3]
        if not slots:
            continue
        first = slots[0]
        assert all(v == (first + i) % 3 for i, v in enumerate(slots))
        remainder = len(slots) % 3
        if remainder:
            states[h] = [first, remainder]
        corrections[h] = sum(
            value[sites[h]["near"][(first + i) % 3]] - value[h]
            for i in range(remainder)
        )
    finished = sum(counts.values())
    weighted = sum(n * value[g] for g, n in counts.items())
    at43 = weighted - sum(corrections.values())
    return finished, weighted, at43, (counts, states)


def run():
    sites, homes, gates, value = meter(HERE.parents[3])
    # Under arbitrary starting doors a 4-origin flight can join the very same
    # 43-origin suffix on the same initial phases. Their rim counts coincide.
    route = [4, 13, 24, 43, 66, 95]
    assert set(route[:-1]) <= set(homes) and route[-1] in gates
    assert len(set(route)) == len(route)
    assert all(v in sites[u]["near"] for u, v in zip(route, route[1:]))
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        archive = json.load(f)
    results = {}
    report = {}
    for name, trial in sorted(archive.items()):
        total, uncorrected, at43, report[name] = readout(
            trial["words"], sites, homes, gates, value
        )
        truth = trial["grants"]
        assert total == sum(truth.values())
        if name.endswith("/outside"):
            assert at43 == value[0] and 0 < at43 < 1
        elif name.endswith("/threeNeighbours"):
            assert at43 == 0 and total == 3 and "4" not in truth
        else:
            assert at43 == truth.get("43", 0) and total - at43 == truth.get("4", 0)
        results[name] = dict(
            rimTotal=total,
            weightedExits=str(uncorrected),
            estimated43=str(at43),
            estimated4=str(total - at43),
        )
    assert any(F(v["weightedExits"]) != F(v["estimated43"]) for v in results.values())
    assert all(
        results[f"{m}/a"]["estimated43"] == results[f"{m}/interleave"]["estimated43"]
        for m in (10, 11)
    )
    original = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    for mask in ("10", "11"):
        assert report[mask + "/three"] == report[mask + "/threeNeighbours"]
        for now, old in (
            ("matched96", "mixedBlocked"),
            ("alternate96", "mixedAlternating"),
        ):
            rec = original[mask]["arms"][old]
            tape = archive[mask + "/" + now]["words"]
            assert all(
                tape.get(str(g), "") == rec["terminalWords"].get(str(g), "")
                for g in gates
            )
            assert report[mask + "/" + now][0][95] == 11
            assert results[mask + "/" + now]["estimated43"] == "48"
    return dict(rimGains={g: str(value[g]) for g in gates if value[g]}, runs=results)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    result = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(result)
    assert result == path.read_text()
    print(
        "Verified the two-source inverse on eighteen supported runs and four off-support controls."
    )
