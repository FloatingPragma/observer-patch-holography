"""Find clock witnesses inside the priced co-moving signed prefixes."""

from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
FACES = HERE.parents[1] / "families/face_returns"
bounded = runpy.run_path(str(FACES / "bounded_charge/read.py"))
assay = bounded["SMALL"]
load, chosen = assay["FIELD"]["load"], assay["chosen"]
visits = runpy.run_path(str(HERE / "read.py"))["visits"]


def check(small):
    name = "small_charge" if small else "bounded_charge"
    data = load(FACES / name / "books.json.gz")
    if small:
        assert data["level"] == 4 and data["placement"] == 1
        graph, drains = assay["PROFILE"]["geometry"](4)
        assert data["drains"] == sorted(drains)
        (q,) = assay["PROFILE"]["kernel"](graph)
        assert q[6] == 1
        rows = {
            2 * h + lane: [2 * n + 1 - lane for n in peers]
            for h, peers in graph.items()
            for lane in (0, 1)
        }
        guides = [data["guides"][0], data["guides"][2]]
    else:
        _, rows, register_q, _ = bounded["PROFILE"]["study"]()
        guides = bounded["PROFILE"]["GUIDES"]
    assert len(data["runs"]) == 2
    for priority, cases in enumerate(data["runs"]):
        roster = {
            str(u): [
                doors,
                sorted((v for v in doors if v in rows), reverse=bool(priority)),
            ]
            for u, doors in rows.items()
        }
        for guide in guides:
            source = guide[0]
            sign = q[source // 2] if small else register_q[source]
            paired, control = (cases[f"{sign}/{setting}"] for setting in (sign, 0))
            if not small:
                q = {}
                sites = set(map(int, paired["base"]))
                for u in sites | {v for u in sites for v in rows[u]}:
                    # The two bounded lanes can have opposite coefficients at one home.
                    assert q.setdefault(u // 2, register_q[u]) == register_q[u]
            route, together = chosen(paired, list(guide), sign, roster, q)
            _, lost = chosen(control, list(guide), 0, roster, q)
            assert lost == len(guide) - 1
            assert paired["frames"][:lost] == control["frames"][:lost]
            track = route[: together + 1]
            if not small:
                relay = 3039 if sign == 1 else 3038
                assert together == 5 and visits(track, relay) == [3, 5]
                assert track[4] == (3214 if sign == 1 else 3215)
            elif sign == -1:
                assert together == 18 and track[0] == track[-1] == 6464
                assert visits(track, 8227) == [3, 15]
                assert visits(track, 8229) == [7, 9, 11]
                assert (track[6], track[13]) == (8252, 8255)
            else:
                assert together == 14 and visits(track, 5764) == [10, 12]
                assert track[-1] == 5790
            if not priority:
                print(name, f"{sign:+}", "priced signed payments", together)


if __name__ == "__main__":
    check(False)
    check(True)
