"""Cross-read the microscopic and free-flight experiments using the same payment ruler."""

from fractions import Fraction
from math import lcm, log2
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
MICRO = (
    EXP
    / "particle_identification/charge/transfer/second/extension/continuous"
    / "whole_current/three/pointer/zero/reciprocal"
)
FORK = (
    EXP
    / "source_cone_geometry/free_release/natural_probe/source_memory"
    / "endpoints/held_motion/live_ruler/differential/radar/after_contact"
)
micro = run_path(str(MICRO / "ruler.py"))
motion = run_path(str(FORK / "read.py"))
tracer_ruler = run_path(str(FORK / "watch/path_ruler/read.py"))


def cross_read():
    data = micro["guard"]["archive"]
    core = data(MICRO / "books.json.gz")
    changed = data(MICRO / "transfer.json.gz")
    extra = data(MICRO / "ruler.json.gz")
    cases = {
        "eight": core["eight"],
        "R": core["nine"],
        "W": changed["W"],
        "K": changed["K"],
    }
    for name, case in cases.items():
        ids = case["sites"]
        roster = {int(h): order for h, order in case["priority"].items()}
        chart = {u: (micro["cold"]["chart"](u), ports) for u, ports in roster.items()}
        rows = {k: (case["shots"] | extra[name])[k] for k in "CWT"}
        assert all(row["recipe"] == k for k, row in rows.items())
        dose = lcm(*(x["repetitions"] for x in rows.values()))
        purchases = {"zero": {}}
        per_port = {}
        for k, shot in rows.items():
            times = dose // shot["repetitions"]
            # A completed source cycle returns its doors. Concatenating
            # complete words puts independently recorded columns at equal dose.
            purchases[f"{ids[k]}/{dose}"] = {
                u: s * times for u, s in shot["books"].items()
            }
            per_port[k] = {}
            for peer in rows:
                tape = bytes.fromhex(shot["books"][str(ids[peer])])
                ports = [tape.count(p) for p in range(3)]
                assert ports[0] == ports[1] == ports[2]
                per_port[k][peer] = Fraction(ports[0], shot["repetitions"])
        tab = motion["RULER"]["table"](
            {"books": purchases}, [ids[k] for k in rows], chart, -1, dose
        )
        values = tuple(tab[ids[a], ids[b]] for a, b in micro["pairs"])
        assert values == micro["distances"](per_port)
        if name == "eight":
            assert values == (
                Fraction(603, 1040),
                Fraction(843, 1040),
                Fraction(21, 26),
            )
        print(name, "one ruler on both instruments:", *values)


def identified_flight():
    book = motion["load"](FORK / "books.json.gz")
    source = motion["load"](FORK.parents[5] / "late.json.gz")["2"]
    chart = {int(u): row for u, row in source["chart"].items()}
    route = {}
    signal = {}
    for name, arm in book["cases"].items():
        pages = arm["flights"]["258"]
        path, stop = motion["R"]["flight"](pages, 258, chart, source["sink"])
        assert stop == source["sink"] and arm["clocks"]["258"] == [2051, 2048]
        # Each receiver confirms the one-surplus path's individual issues.
        returns = [j for j, (_, _, v) in enumerate(path, 1) if v == 258]
        assert returns[0] == 2 and path[1] == (293, 0, 258)
        assert returns == ([2] if name == "caught" else [2, 4, 8, 14])
        assert path[2] == (258, 0, 281)
        payer, port, destination = path[3]
        assert payer == 281 and destination == (286 if name == "caught" else 258)
        first = next(b % 8 for b in bytes.fromhex(pages["281"]) if b % 8 < 3)
        assert port == first and chart[281][0][port] == destination
        signal[name] = destination
        route[name] = path
    assert route["direct"] == route["delayed"] and route["direct"] != route["caught"]
    assert len(route["direct"]) == 1532 and len(route["caught"]) == 9
    assert route["direct"][1] == route["direct"][13]
    # A registered, equally weighted list of preparations. This counts
    # shared distinctions in that ensemble; it supplies no thermal weight.
    shared = run_path(str(FORK / "watch/common_readings/read.py"))["run"]()
    assert shared == signal
    p = Fraction(sum(x == 258 for x in signal.values()), len(signal))
    h = -sum(float(w) * log2(float(w)) for w in (p, 1 - p))
    assert p == Fraction(2, 3) and abs(h + float(p) - log2(3)) < 1e-13
    print("Receipt clock 258: 2049 to 2052. Responded/caught routes: 1532/9.")
    print(
        "Shared source class", signal, "has", h, "bits for equal preparation weights."
    )
    # Under the source controls, the measured path includes four or one
    # arrivals at 258. Equal binary entropy does not select their mean.
    count = {name: sum(v == 258 for _, _, v in path) for name, path in route.items()}
    assert count == {"caught": 1, "direct": 4, "delayed": 4}
    for answered, mean in (
        (Fraction(1, 4), Fraction(7, 4)),
        (Fraction(3, 4), Fraction(13, 4)),
    ):
        assert (1 - answered) * count["caught"] + answered * count["direct"] == mean
    assert -sum(w * log2(w) for w in (0.25, 0.75)) == -sum(
        w * log2(w) for w in (0.75, 0.25)
    )
    print("Equal source-class entropies, held ensemble means 7/4 and 13/4 returns.")
    prices = tracer_ruler["measure"]()
    for dose, v in prices.items():
        low, high = v["length"]
        assert len(v["squared"]) == 12 and v["per_tick"] == (low / 3, high / 3)
        print(
            dose,
            "path length",
            float(low),
            "to",
            float(high),
            "per 258 tick",
            float(low / 3),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cross_read()
    identified_flight()
