"""Predict the signed order at both neighbours after U's two requests."""

from collections import Counter
from runpy import run_path
from pathlib import Path

J = run_path(str(Path(__file__).resolve().with_name("first_job.py")))


def predict(chart, actors, books, cuts):
    u, c, p, s = actors
    members = [u, s] + [v for q in (u, s) for v in chart[q][0] if v not in (u, s)]
    new = {v: books[v] for v in actors}
    for lengths, _ in cuts[::2]:
        pos = dict(zip(members, lengths, strict=True))
        # Only the passive cut and the first two issues in its next burst.
        j = pos[u]
        assert books[u][j] < 3 and (books[u][j + 1] >= 3 or books[u][j + 2] >= 3)
        for x in books[u][j : j + 2]:
            if x >= 3:
                break
            v = chart[u][0][x]
            y = 3 + chart[v][1].index(u)
            start = pos[v]
            assert v in (c, s)
            assert books[u].count(x, 0, j) == books[v].count(y, 0, start)
            page = new[v]
            end = page.index(y, start)
            assert all(z >= 3 for z in page[start:end])
            new[v] = page[:start] + bytes([y]) + page[start:end] + page[end + 1 :]
    return new


def verify():
    free = J["read"]("outside_job", "S")
    own = J["read"]("own_job", "own")
    tables = {}
    for level, rev in J["T"]["PANELS"]:
        for flip in (False, True):
            chart, at = J["P"]["layout"](level, flip)
            actors = tuple(at[k] for k in (2034, 2039, 2045, 1941))
            u, c, p, s = actors
            changed = Counter()
            launches = []
            for key, (run, _, _) in free.items():
                if key[:3] != (level, rev, flip):
                    continue
                books, _ = J["check_arm"](run, chart, actors, s, "????")
                expected = predict(chart, actors, books, run[0])
                paid, _ = J["check_arm"](own[key][2], chart, actors, None, "UU")
                for v in actors:
                    assert expected[v] == paid[v]
                    changed[v] += int(books[v] != paid[v])
                if key[4] in ("-", "3", "4", "34"):
                    launches.append((books, paid))
            assert len(launches) == 4
            for side in (0, 1):
                for v in actors:
                    pages = [trial[side][v] for trial in launches]
                    n = min(map(len, pages))
                    assert len({page[:n] for page in pages}) == (
                        4 if v in (u, c) else 1
                    )
                    if v in (p, s):
                        assert len(set(pages)) == 1 and n == 60
            tables[level, rev, flip] = tuple(changed[v] for v in actors)
    for (level, rev, flip), counts in tables.items():
        nc = (30 if flip else 0) if level == 202 else (23 if flip else 18)
        assert counts == (0, nc, 0, 108 if flip else 0)
    print("648 ordered comparisons for each observer", tables)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
