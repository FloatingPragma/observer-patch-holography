"""Audit both panels, calibrate by returns, then test every change of opening."""

from itertools import product
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "three_read.py"))
PERIODS = (10, 30, 30, 20, 30, 30, 20, 15, 15)
COMMUTE = (120, 24, 24, 24, 48, 48, 0, 0, 0)


def graph(observed):
    """Rebuild the exploration separately using each panel's answers."""
    queue = [observed[""]]
    paths = {queue[0]: ""}
    trials = {"B"*i for i in range(11)}
    edges = {}
    for x in queue:
        for c in "AB":
            word = paths[x]+c
            y = edges[x, c] = observed[word]
            trials.add(word)
            if y not in paths:
                paths[y] = word
                queue.append(y)
    assert trials == set(observed)
    for c in "AB":
        assert {edges[x, c] for x in paths} == set(paths)
    for word in observed:
        assert walk(edges, queue[0], word) == observed[word]
    return edges, paths


def walk(edges, x, word):
    for c in word:
        x = edges[x, c]
    return x


def transfer(edges, paths, opening):
    """The paths force the only possible correspondence. Check all edges."""
    image = {x: walk(edges, opening, word) for x, word in paths.items()}
    return len(set(image.values())) == len(paths) and all(
        image[y] == edges[image[x], c] for (x, c), y in edges.items()
    )


def main():
    data = json.loads(gzip.decompress((HERE / "opposite.json.gz").read_bytes()))
    mount, offsets = data["mount"], data["offsets"]
    tags = [f"{i}{j}" for i, j in product(range(3), repeat=2)]
    assert set(offsets) == set(tags) and mount["pilots"] == [38, 77]
    cuts, graphs = {}, {}
    for side in range(2):
        receivers = [str(v) for _, arms in mount["layout"]
                     for _, v, _ in arms[2*side:2*side+2]]

        def read(case):
            return LAB["panel"](mount, {v: case["books"][v] for v in receivers}, side)

        returns = [(i, t) for t in tags for i in range(1, 11)
                   if read(offsets[t]["B"*i]) == read(offsets[t][""])]
        assert returns == [(10, "00")]
        for n, t in enumerate(tags):
            observed = {w: read(case) for w, case in offsets[t].items()}
            edges, paths = graph(observed)
            assert graphs.setdefault(t, edges) == edges and len(paths) == 120
            if side == 0:
                for word, case in offsets[t].items():
                    cut = LAB["audit"](mount, case, word, False, tuple(map(int, t)))
                    assert cuts.setdefault(observed[word], cut) == cut
            for x in paths:
                assert next(i for i in range(1, 121) if walk(edges, x, "B"*i) == x) == PERIODS[n]
            assert sum(walk(edges, x, "ABBBBB") == walk(edges, x, "BBBBBA")
                       for x in paths) == COMMUTE[n]
            valid = {x for x in paths if transfer(edges, paths, x)}
            assert valid == {x for x in paths if n == 0 or x[0] == 4}
            if n:
                # A failure with all four records directly present.
                assert any(v != w and "A"+v in observed and "A"+w in observed
                           and observed["A"+v] != observed["A"+w]
                           for w, x in observed.items() for v in [paths[x]])
    assert len(set(cuts.values())) == len(cuts) == 120
    original = json.loads(gzip.decompress((HERE / "three.json.gz").read_bytes()))
    obs = {w: LAB["panel"](original, case["books"], 0)
           for w, case in original["forward"].items()}
    reference = {(obs[w[:-1]], w[-1]): x for w, x in obs.items() if w and w[:-1] in obs}
    assert graphs["00"] == reference
    print(sum(map(len, offsets.values())), "trials. Nine graphs of 120. One transfers everywhere.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
