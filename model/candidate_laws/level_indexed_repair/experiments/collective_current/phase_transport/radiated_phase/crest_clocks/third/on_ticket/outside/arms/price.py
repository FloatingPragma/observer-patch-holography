"""An exact first-delivery price ceiling if two directed responses repeat."""

from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE / "flight.py"))
LAB = FLIGHT["LAB"]["LAB"]
F, P, R, B = (FLIGHT[k] for k in ("F", "P", "R", "B"))
U, V = 62739, 62748
BOTH = {(F, R), (R, F)}
ROUTE = ((F, R, 8), (R, U, 8), (U, V, 8), (V, U, 9), (U, R, 9),
         (R, F, 9), (F, B, 9), (B, F, 10), (F, R, 10))
PRICED = (0, 1, 2, 5, 6)


def prices(original, v):
    m, far, load = (original[k] for k in ("m", "far", "load"))
    copy = load(original["HERE"].parent / "contacts.json.gz")[f"{v}/2/three/period"]
    trial = load(m["TRAIN"] / "on_ticket/survey.json.gz")[f"{v}/2/three/prompt"]
    chart = {int(u): t for u, t in copy["chart"].items()}
    table = far["WORK"]["table"](copy, tuple(map(int, trial["chart"])), chart, -1, 96)
    return [table[ROUTE[i][:2]] for i in PRICED]


def collapse(key, repeat):
    (u, incoming, outgoing), i, j = key
    link = incoming[i], u
    return link if link in repeat else (*link, incoming, outgoing, i, j)


def difference(paths, start, end):
    d = paths[end].copy()
    LAB["add"](d, paths[start], -1)
    return d


def check_graph(links, repeat):
    g = {a: [(b, collapse(key, repeat), sign) for b, key, sign in steps]
         for a, steps in links.items()}
    path, group, span = LAB["paths"](g)
    assert group[F, R, 1] == group[F, R, 2]
    ref = difference(path, (F, R, 1), (F, R, 2))
    assert sum(ref.values()) == 4

    labels = []
    for u, v in zip(ROUTE, ROUTE[1:]):
        (label,) = [t for b, t, sign in g[u] if b == v and sign == 1]
        labels.append(label)
    first, fourth = labels[0], labels[5]
    test = ref.copy()
    LAB["add"](test, {first: 1, fourth: 1}, -2)
    assert (not span.reduce(test)) == (repeat == BOTH)
    if repeat != BOTH:
        # A perturbation can hold the opening fixed while increasing both
        # limiting delays by the same amount. The other three have slack.
        fixed = LAB["Circuits"]([*span.basis.values(), ref, {first: 1, fourth: -1}])
        assert fixed.reduce({first: 1})


def check(extended=False):
    original = run_path(str(FLIGHT["FIRST"] / "read.py"))
    # The first-receipt reader checks the long guide's bounds inside compare().
    original["compare"](original["train"](), original["guides"]())
    upper, guide = Q(305392, 1000000), Q(39045, 1000)
    assert Q(23)/(upper*guide) > Q(1928, 1000)
    assert 23-upper*guide > Q(11075, 1000)
    data = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    for v in (0, 1):
        squares = prices(original, v)
        assert [288*x for x in squares] == [193, 192, 192-v, 193, 192]
        assert Q(18, 193) == 1/(16*max(squares)) < Q(305392, 1000000)**2
        # Remove the separate launch group, including prepared contact 64158.
        row = data[f"52/{v}/2/three"]
        panel = {int(u): FLIGHT["LAB"]["decode"](row, int(u)) for u in row["books"]
                 if int(u) not in (64132, 64146, 64157, 64158)}
        assert len(panel) == 15
        if extended:
            panels = json.loads(gzip.decompress((HERE / "flights.json.gz").read_bytes()))
            both = {"books": row["books"] | panels[f"52/{v}"]["books"]}
            panel = {int(u): FLIGHT["LAB"]["decode"](both, int(u))
                     for u in both["books"] if int(u) != 64158}
            assert len(panel) == 57
        graph = LAB["passages"](panel, -1)
        for repeat in (set(), {(F, R)}, {(R, F)}, BOTH):
            check_graph(graph, repeat)
    print(len(panel), "books. Two repeating directions give squared ceiling 18/193.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--extended"]):
        raise SystemExit("Enable assertions. Use --extended for the larger graph.")
    check(bool(sys.argv[1:]))
