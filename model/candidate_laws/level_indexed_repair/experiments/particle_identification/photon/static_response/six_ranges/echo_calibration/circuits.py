"""Read the held circuit forecast from bilateral tickets and the caller's clock."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "read.py"))


def check(level):
    original, choices, work = READER["reference"](level)
    archive = READER["archive"](HERE / f"circuits{level}.json.gz")
    ring = tuple(original["sites"][:6])
    assert archive["sites"] == original["sites"]
    reference = run_path(str(HERE.parents[1] / "read.py"))
    paths, _, _ = reference["read_records"](original, reference["MOUNTS"])
    expected = {}
    prior = {(panel, chosen[1]) for panel, chosen in choices.items()}
    for source, shots in paths.items():
        mount, caller = source.split("/")
        seen = set()
        for j, sequence in enumerate(shots):
            middle = sequence[1:]
            if int(caller) not in middle:
                continue
            length = middle.index(int(caller)) + 1
            circuit = sequence[: length + 1]
            if set(circuit) <= set(range(6)) and circuit not in seen:
                seen.add(circuit)
                expected[f"{source}/{circuit[1]}/{j}"] = circuit, sequence[length + 1]
    assert set(expected) == set(archive["panels"])
    scores = defaultdict(Counter)
    examples = defaultdict(list)
    for key, panel in archive["panels"].items():
        mount, a, b, j = key.split("/")
        a, b, j = int(a), int(b), int(j)
        circuit, next_station = expected[key]
        assert (panel["shot"], tuple(panel["route"])) == (j, circuit)
        ((mode, run),) = panel["runs"].items()
        assert mode == "third/native/2/now" and run["stop"] == "ack"
        clocks = run["clocks"]
        assert clocks[0][:2] == [ring[a], original["sites"][6 + a]]
        assert clocks[1][:2] == [ring[b], original["sites"][6 + b]]
        assert clocks[0][1] == clocks[0][2] and clocks[1][1] != clocks[1][2]
        events, _ = READER["clocked_books"](run, ring, archive["chart"], "native")
        path, queues = READER["science_path"](events, ring, clocks, ring[a])
        assert path == tuple(ring[i] for i in circuit) + (
            original["sites"][next_station],
        )
        opening, receipt, closing = queues[ring[a]]
        assert [opening[0], receipt[0], closing[0]] == [True, False, True]
        (admission,) = run["admits"]
        assert admission[0] == ring[a] and admission[3] == 2
        length = len(circuit) - 1
        elapsed = closing[2] - opening[2]
        earlier = (f"{mount}/{a}/{b}", circuit) in prior
        scores[earlier][length, elapsed] += 1
        examples[mount, a, b].append(
            (length, j, circuit, receipt[2] - opening[2], elapsed)
        )
    for enrolled, counts in sorted(scores.items()):
        print(
            f"Level {level}, previously enrolled {enrolled}: (payments, closing ticks)",
            dict(counts),
        )
    for pair, observations in sorted(examples.items()):
        if pair[0] == "near" and len({row[-1] for row in observations}) > 1:
            mount, a, b = pair
            print(
                f"Level {level}, {pair}, work numerator {work[mount][a][b]}:",
                sorted(observations),
            )
            break
    return scores


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the bilateral comparisons.")
    for level in (1, 202):
        check(level)
