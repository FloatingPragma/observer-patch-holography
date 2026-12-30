"""Audit post-science pilot returns and the admissible two-job clock reading."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
OPT, SOLVE, load = BASE["OPT"], BASE["SOLVE"], BASE["load"]


def read(panel, ref, variant, mark=19, extend=()):
    rows = []
    for guide, sources in panel["trials"].items():
        for occ, study in sources.items():
            orig = ref["trials"][guide][occ]
            chart = panel["roster"]
            b = study["runs"][
                f"{variant}/{mark}"
                + ("/" + "+".join(map(str, extend)) if extend else "")
            ]
            events, tickets, order = OPT["books"](b["prior"], b["words"], chart)
            drivers = set(study["drivers"])
            p = 12
            motor = study["drivers"][-1]
            (y,) = [j for j in chart[str(motor)]["doors"] if j % 10**6 == 788051]
            pilots = {u for u in tickets if u[0] in drivers}
            ys = sorted(u for u in tickets if u[0] == y)
            later = set(ys[1:])
            path = OPT["ordinary"](15, tickets, pilots | later)
            assert set(tickets) == pilots | later | {u for u, v in path}
            assert path[-1][0] == ys[0] and path[-2][1][0] == y
            ev0, t0, _ = OPT["books"](orig["prior"], orig["words"], ref["roster"])
            path0 = OPT["ordinary"](15, t0, {u for u in t0 if u[0] in drivers})
            assert path == path0
            assert [events[n] for pair in path for n in pair] == [
                ev0[n] for pair in path0 for n in pair
            ]
            assert (
                b["opening"] == orig["opening_bids"]
                and b["closing"] == orig["closing_bids"]
            )
            anchors = {}
            for j in drivers:
                ii = sorted(u for u in pilots if u[0] == j)
                assert len(ii) == (
                    3 * (mark + 1) if j == motor else 72 if j % 10**6 in extend else 57
                )
                port = chart[str(j)]["doors"][0]
                offset = next(i for i, u in enumerate(ii) if tickets[u][0] == port)
                for i, u in enumerate(ii):
                    anchors[u] = (("issue", guide, occ, j), 1 + F(i - offset, 3))
            pairs = [(int(k), v) for k, v in study["clocks"].items()] + [(y, motor)]
            for site, payer in pairs:
                ticks = sorted(
                    v for u, v in tickets.items() if u[0] == payer and v[0] == site
                )
                assert len(ticks) == (
                    mark + 1
                    if payer == motor
                    else 24
                    if payer % 10**6 in extend
                    else 19
                )
                g = ("receive", site, payer)
                if site not in (p, y):
                    g += (guide, occ)
                for i, n in enumerate(ticks, 1):
                    assert n not in anchors
                    anchors[n] = (g, i)
            for node, name in zip(
                (*path[-2], *path[-1]), ("P", "Y", "turn", "O"), strict=True
            ):
                assert node not in anchors
                if guide == "ring":
                    anchors[node] = ((occ == "1", name), 0)
            launch = sorted(u for u in pilots if u[0] == motor and tickets[u][0] == y)[
                mark - 1
            ]
            next_pilot = min(u for u in pilots if u[0] == motor and u > launch)
            return_to_o = [tickets[u] for u in later if tickets[u][0] == motor]

            if variant == "withheld":
                assert not return_to_o
            else:
                (ret,) = return_to_o
                assert tickets[launch] < max(later) and tickets[max(later)] == ret
                if variant == "split":
                    assert launch < ret < next_pilot
                if occ == "0" and guide == "ring":
                    in_window = sorted(
                        u for u in pilots if u[0] == motor and tickets[u][0] == y
                    )[8]
                    inside_y = tickets[in_window]
                    assert path[-2][1] < inside_y < ys[0]
                    r = path[-1][1]
                    other = sorted(
                        u for u in pilots if u[0] == motor and in_window < u < r
                    )
                    assert len(other) == 2
                    assert anchors[other[-1]][1] - anchors[in_window][1] == F(2, 3)
                    assert anchors[launch][1] - anchors[in_window][1] == mark - 9
                    assert (
                        anchors[tickets[launch]][1] - anchors[inside_y][1] == mark - 9
                    )
                    assert anchors[next_pilot][1] - anchors[launch][1] == F(1, 3)
            rows.append((order, anchors))
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = load(HERE / "books.json.gz")
    reference = load(HERE.parent / "books.json.gz")
    for width, panel in data.items():
        for mark in (19, 22):
            settings = (
                [()]
                if mark == 19
                else [
                    (),
                    (788054,),
                    (788063,),
                    (788054, 788063),
                    (25, 788054, 788063),
                    (25, 788046, 788054, 788063),
                ]
            )
            for extend in settings:
                for variant in ("full", "split", "withheld"):
                    rows = read(panel, reference[width], variant, mark, extend)
                    paths = SOLVE["closure"](SOLVE["constraints"](rows, F(1, 65536)))
                    expected = variant == "full" or (
                        mark == 22 and 788063 not in extend
                    )
                    assert bool(paths) == expected
                    if expected and variant == "split":
                        assert paths[(False, "Y"), (False, "O")] > F(1, 3)
        print(
            f"{width}: split held turn rejected by a continuously operating K→O reference."
        )
