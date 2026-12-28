"""Read the number of copies at one observer, then audit all contact words."""

from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import infer  # noqa: E402


def trials(graph, level):
    sites = sorted(graph)
    sample = sites if not level else [sites[i * (len(sites) - 1) // 8] for i in range(9)]
    for copies in (0, 1, 3):
        yield copies, ()
        for source in sample:
            yield copies, (source,)
    if level == 1:
        for copies in (0, 1):
            yield copies, (0, 0)


def calibrate(graph, doors):
    # Maximal receipt increment from a single grant at any working site.
    maxima = dict.fromkeys(graph, 0)
    for source in graph:
        u = source
        issues = Counter()
        while u is not None:
            v = graph[u][(doors[u] + issues[u]) % 3]
            issues[u] += 1
            u = v
        issues[source] -= 1
        for v, n in issues.items():
            maxima[v] = max(maxima[v], n)
    return [[u for u in sorted(graph) if u % 2 == lane and None not in graph[u]
             and maxima[u] < 3] for lane in (0, 1)]


def receipts(word):
    return sum(k >= 3 for k in word)


def check_contacts(graph, doors, local, copies, extra):
    # Open exposures only after forming the independent clock readings.
    single = infer.predict(graph, doors, extra)
    for u, row in graph.items():
        word = local[u]
        n = 0
        for k in word:
            assert k < 6
            if k < 3:
                assert k == (doors[u] + n) % 3
                n += 1
            else:
                assert row[k - 3] is not None
        for k, v in enumerate(row):
            sent = word.count(k)
            assert sent == copies + single[u][k]
            if v is not None:
                assert sent == local[v].count(3 + graph[v].index(u))


def main():
    archive = infer.book(HERE / "standards.json.gz")
    spheres = infer.book(HERE / "spheres.json.gz")
    assert len(archive) == len(spheres) == 8
    table = [line.split("|")[1:-1] for line in (HERE / "REFERENCE.md").read_text(
        encoding="utf-8").splitlines() if line.startswith("| ") and line[2].isdigit()]
    assert len(table) == 10
    correct = controls = total = 0
    for row, case, runs in zip(table[:8], spheres, archive, strict=True):
        graph = {int(u): row for u, row in case["graph"].items()}
        _, h = infer.decode(graph, 0, case["reports"][0])
        assert h == infer.decode(graph, 1, case["reports"][1])[1]
        choices = calibrate(graph, h)
        meters = [group[0] for group in choices]
        assert row[0].strip() == f"{case['level']} {'varied' if case['varied'] else 'default'}"
        assert list(map(int, row[1:])) == [*map(len, choices), *meters]
        baseline = None
        print(case["level"], case["varied"], list(map(len, choices)), meters, flush=True)
        for raw, (copies, extra) in zip(runs, trials(graph, case["level"]), strict=True):
            local = dict(zip(sorted(graph), map(bytes.fromhex, raw), strict=True))
            counts = [receipts(local[u]) for u in meters]
            guesses = [n // 3 for n in counts]
            for lane in (0, 1):
                losses = [local[u].count(row.index(None)) for u, row in graph.items()
                          if None in row and u % 2 == lane]
                assert len(losses) == (15 if case["level"] == 3 else 3)
                assert min(losses) == copies
            if copies == 1 and not extra:
                baseline = [local[u] for u in meters]
            if len(extra) < 2:
                assert guesses == [copies, copies]
                correct += 1
            else:
                assert counts == [3 * (copies + 1)] * 2
                if not copies:
                    assert meters == ([8, 1] if case["varied"] else [2, 1])
                    assert all((word == local[u]) == case["varied"]
                               for u, word in zip(meters, baseline, strict=True))
                    if case["varied"]:
                        for u, (site, entries) in zip(meters, table[8:], strict=True):
                            assert int(site) == u
                            assert entries.strip() == ", ".join(
                                ("+" if k >= 3 else "−") + str(graph[u][k % 3])
                                for k in local[u])
                controls += 1
            check_contacts(graph, h, local, copies, extra)
            total += sum(map(receipts, local.values()))
    print("Both readers", correct, "joint overcounts", controls, "receipts", total)
    assert (correct, controls, total) == (414, 4, 974933)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
