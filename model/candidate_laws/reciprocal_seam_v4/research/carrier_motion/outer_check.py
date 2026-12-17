"""Independent checks after opening the directed sequence and charge records."""

import json
from itertools import pairwise
from math import exp, pi

import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix

from . import joint_audit as audit
from . import light_score, wave_source
from .outer_echo import DEN, EDGES, EPS, NAMES, OUTPUT, RAW, SHOTS, raw_counts
from .registration import HERE, digest


def read(key):
    return json.loads((HERE / (key + ".json")).read_bytes())


def moves(facts, source):
    a, _b = source["source"]
    r, s, t = source["guards"]
    setup = audit.survey([(r, a), (s, a), (t, s), (s, a)])
    return occupations(setup, facts["order"], "P", NAMES, EDGES)


def occupations(setup, order, home, names, edges):
    j = dict.fromkeys(edges, 0j)
    x = dict.fromkeys(edges, 0.0)
    p = {}
    cond = {}
    bound = 0
    # Continuous simplex measures instead of a flat Gauss rule with
    # Bessel densities. Differentiate the ordered vacuum product.
    for site in names:
        mass, terms, route, radius = audit.integral(
            setup,
            home + site,
            order,
            lenses=setup[1][:2],
            occupation_rule=lambda swap: audit.simplex(swap, degree=5),
        )
        assert abs(mass.imag) < 1e-10
        p[site] = float(mass.real)
        cond[site] = "".join(route)
        bound = max(bound, radius)
        for q, ((start, end), group) in enumerate(
            zip(pairwise(route), order, strict=True)
        ):
            for link in group:
                if start in link:
                    assert link[0] == start
                    j[link] += terms[q]
                    if end != start:
                        x[link] += mass.real
    assert abs(sum(p.values()) - 1) < 1e-10
    assert max(abs(v.imag) for v in j.values()) < 1e-10
    assert bound < 0.6
    return {
        "mass": p,
        "integrated": {k: v.real for k, v in j.items()},
        "crossed": x,
        "routes": cond,
        "drive_bound": bound,
    }


def chart_setup(chart, names, panel, source):
    cfg = chart["support"]
    assert wave_source.build(wave_source.fork.cached(chart["ports"]), 14)[0] == cfg
    e = cfg["field"]
    nf = len(cfg["areas"])
    idx = {}
    rows = []
    for k, (a, _, b, _, i, j) in enumerate(e):
        idx[a, b] = (k, 1)
        idx[b, a] = (k, -1)
        rows.append((k, i, 1))
        if j >= 0:
            rows.append((k, j, -1))
    c = csr_matrix(
        ([v for i, j, v in rows], ([i for i, j, v in rows], [j for i, j, v in rows])),
        shape=(len(e), nf),
    )
    eye = [idx[i, j][0] for i, _, j, _ in panel]
    assert all(e[i][:4] == p for i, p in zip(eye, panel, strict=True))
    tree = nx.Graph([tuple(k) for k in EDGES])

    def wire(i, j):
        pos, sign = idx[i, j]
        d = np.zeros(len(e))
        d[pos] = sign
        return d

    links = {g: wire(names[g[0]], names[g[1]]) for g in [*EDGES, "YT", "YW", "TX"]}
    ref = np.zeros(len(e))
    for root, tips in [
        (1549354374, [names["H"], 1549365833, 1549354380]),
        (1549354381, [1549354378, 1549354373, 1549354383]),
        (1549365885, [1549365877, 1549365882, 1549365887]),
    ]:
        for tip in tips:
            if (tip, root) in idx:
                ref += wire(tip, root)
    a, b = source["source"]
    r, s, t = source["guards"]
    ref += wire(r, a) + 2 * wire(s, a) + wire(t, s)
    base = {}
    for site in NAMES:
        val = ref.copy()
        for i, j in pairwise(nx.shortest_path(tree, site, "H")):
            val += wire(names[i], names[j])
        base[site] = val
    return c, np.array(cfg["areas"]), eye, links, base, 3 * wire(a, b)


def forward(setup, order=(), jump=None, currents=None, launch="P"):
    # Evolve the electric and magnetic readings directly, without
    # the response matrix fitted by the blind reader.
    c, areas, eye, edges, base, pulse = setup
    field = np.column_stack([*base.values(), base["P"] + pulse, base[launch]])
    phi = np.zeros((len(areas), field.shape[1]))
    records = []
    for n in range(10):
        if jump == n:
            field[:, -1] += pulse / 2
        charge = field.copy()
        if n < len(order):
            for link in order[n]:
                charge[:, -1] -= currents["integrated"][link] * edges[link]
                field[:, -1] -= currents["crossed"][link] * edges[link]
        phi -= c.T @ charge / 3
        field += (c @ (phi / areas[:, None])) / 3
        records.append(field[eye])
    y = np.stack(records)
    return {s: y[:, :, j] for j, s in enumerate(NAMES)}, y[:, :, -2], y[-1, :, -1]


def launch_y(setup):
    c, areas, _, edges, base, pulse = setup
    # Seed all independent localized field columns and two initial charges.
    # Follow columns *forward* to the contacts used for the second launch.
    from scipy.sparse import diags, eye, hstack

    v = hstack(
        (3 * c, csr_matrix(np.stack((base["Y"], pulse)).T)), format="csr", dtype=complex
    )
    phi = hstack((3j * eye(len(areas)), csr_matrix((len(areas), 2))), format="csr")
    pulls = ["YW", "YT", "TX"]
    taps = csr_matrix(np.stack([edges[e] for e in pulls]))
    modes = []
    for _ in range(5):
        modes.append((taps @ v).toarray())
        phi -= c.T @ v / 3
        v += c @ (diags(1 / (3 * areas)) @ phi)
    out = np.stack(modes)
    modes, means, strict = out[:, :, :-2], out[:, :, -2].real, out[:, :, -1]
    # Earliest strict service is immediately after interval two.
    assert (
        not strict[:1, 1].any() and not strict[:2, 2].any() and not strict[:3, 0].any()
    )
    sd = float(np.linalg.norm(modes[:3, 1], axis=-1).max())
    mu = float(abs(means[:3, 1]).max())
    assert (
        sd <= 6
        and mu <= 2
        and 2 * audit.CHI * np.linalg.norm(modes, axis=-1).max() < 0.1
    )
    assert abs(means).max() <= 2
    shifts = {
        "Y": np.zeros(3),
        "W": np.array([-1, 0, 0]),
        "T": np.array([0, -1, 0]),
        "X": np.array([0, -1, -1]),
    }
    transfer = (
        (1 - 36 / 30**2) * (pi / 4) ** 2 / (2 * ((pi / 4) ** 2 + (65 / 216) ** 2))
    )
    assert transfer > 0.4
    predictions = []
    for t in range(4):
        order = [[], [], [], [], ["YW"]]
        if t:
            order[t - 1] = ["YT"]
            order[3] = ["TX"]
        graph = nx.Graph([tuple(e) for row in order for e in row])
        kernel = (graph, pulls, modes, {"Y": means}, shifts)
        current = occupations(kernel, order, "Y", list(graph), pulls)
        assert not t or current["crossed"]["YT"] > transfer
        predictions.append((order, current))
    return predictions, {"max_abs_mean": mu, "max_sd": sd, "minimum_crossing": transfer}


def followup(setup, raw):
    extra, first, second, batch = map(
        read, ("outer_shortcut", "outer_net", "outer_follow", "outer_visit")
    )
    assert all(
        j["manifest_sha256"] == raw["manifest_sha256"]
        for j in (extra, first, second, batch)
    )
    assert batch["forecast"] == digest(HERE / "outer_net.json")
    assert second["input"] == digest(HERE / "outer_visit.json")
    assert all(j["trials"] == SHOTS and j["band"] == 64 for j in (extra, batch))
    c, areas, eye, edges, base, pulse = setup
    launch = (c, areas, eye, edges, {**base, "P": base["Y"] - edges["YT"]}, pulse)
    pilot = forward(launch)[0]["P"]
    predictions, summary = launch_y(setup)

    def gap(report, pre):
        return float(
            abs(
                np.concatenate(
                    [np.array(raw_counts(report[h]), float) / DEN for h in "PW"],
                    axis=-1,
                )
                - pre
            ).max()
        )

    summary["pilot_error"] = gap(extra["held_after_transfer"], pilot)
    errors = []
    for n, (survey, reveal) in enumerate(
        zip(batch["survey"], raw["opened"], strict=True)
    ):
        assert reveal["cut"] in (2, 3)
        for j, (line, opened) in enumerate(
            zip(survey["blind"], survey["opened"], strict=True)
        ):
            t = opened["extra"]
            order, current = predictions[t]
            y = forward(setup, order, reveal["cut"], current, launch="Y")[2]
            errs = [abs(current["mass"][s] - p) for s, p in opened["weights"].items()]
            assert max(errs) < 1e-11
            for h in "PW":
                pred = second["surveys"][h][n][j]
                assert t == pred["extra"]
                assert abs(pred["fraction"] - 0.5) < pred["radii"][4]
                for idx, link in [(1, "YW"), (3, "TX"), (-1, "YT")]:
                    assert (
                        abs(pred["cross_" + link] - current["crossed"][link])
                        < pred["radii"][idx]
                    )
            errors.append(
                {
                    "slot": t,
                    "cut": reveal["cut"],
                    "late_error": gap(line, y),
                    "solver_gap": max(errs),
                }
            )
    assert max([summary["pilot_error"]] + [r["late_error"] for r in errors]) < EPS
    return {
        **summary,
        "cases": errors,
        "crossings": [t["crossed"] for _, t in predictions],
    }


def bound():
    # Each parameter multiplies a unit far-site projector in a
    # path with bounded displacement and a scalar quadratic price.
    r = 15
    peak = (1 + r) * exp((0.1 * 1.2 + 5 / 108) * r + (0.1 * r) ** 2 / 2)
    # A monic Chebyshev polynomial on [0,1] majorizes the minimal
    # squared norm of the monic orthogonal polynomial of degree five.
    return 10 * (1 + pi**2 / 32) ** 9 * peak * 2 ** (-18) / r**10


def make():
    raw = read("outer_returns")
    common = read("outer_space")
    receipt = read("outer_echo")
    source = read("light_capture")
    blind = read("light_blind")
    chart = read("outer_chart")
    names = read("compass_source")["names"]
    assert raw["support"] == digest(HERE / "outer_chart.json")
    assert common["signal"] == digest(OUTPUT) and receipt["input"] == digest(RAW)
    assert all(
        t["manifest_sha256"] == chart["manifest_sha256"]
        for t in (raw, receipt, common, source, blind)
    )
    addresses = set(names.values()) | set(source["source"]) | set(source["guards"])
    for panel in raw["panels"].values():
        present = {a for k in panel for a in k[::2]}
        assert not addresses.intersection(present)
        addresses.update(present)
    panels = raw["panels"]["P"] + raw["panels"]["W"]
    setup = chart_setup(chart, names, panels, source)
    spread, quiet, active, drive, norm = raw["bounds"]
    assert (
        spread < 5.38 and quiet < 1.74 and active < 8.31 and drive < 0.78 and norm < 15
    )
    tail = 15 * 2 * 5.38 * exp(-0.5 * ((64 - 8.31) / 5.38) ** 2)
    assert tail < 1e-18
    sampling = 2 * 6000 * exp(-SHOTS * (4.9e-9 / 64) ** 2 / 2)
    assert sampling < 1e-16
    assert bound() < 1e-11
    result = []
    for n, reveal in enumerate(raw["opened"]):
        current = moves(reveal, source)
        held, strict, signal = forward(setup, reveal["order"], reveal["cut"], current)
        solver_gap = max(
            abs(current["mass"][s] - v) for s, v in reveal["validation"].items()
        )
        assert solver_gap < 1e-11
        errors = {}
        for i, h in enumerate("PW"):
            actual = raw["surveys"][h]
            pred = receipt["surveys"][h][n]
            loc = common["homes"][h]["records"][n]
            win = slice(i * 26, (i + 1) * 26)

            def check(x, target, win=win):
                return float(
                    abs(np.array(raw_counts(x), float) / DEN - target[..., win]).max()
                )

            clock = {e: j + 1 for j, row in enumerate(reveal["order"]) for e in row}
            assert clock == pred["visits"] and pred["source_cut"] == reveal["cut"]
            assert all(
                r["route"] == current["routes"][s] for s, r in loc["arrivals"].items()
            )
            calibration = max(
                [
                    check(actual["source"], strict[5:8]),
                    *[check(actual["pilots"][s], held[s]) for s in NAMES],
                ]
            )
            test = check(actual["reports"][n]["late"], signal)
            assert max(calibration, test) < EPS
            delta = [
                abs(current[k][e] - pred[k][e])
                for k in ("integrated", "crossed")
                for e in EDGES
            ]
            assert max(np.array(delta) - pred["radius"][:16]) <= 0
            assert abs(pred["fraction"] - 0.5) < pred["radius"][-1]
            error = {
                s: abs(v["mass"] - current["mass"][s])
                for s, v in loc["arrivals"].items()
            }
            assert all(t <= loc["arrivals"][s]["radius"] for s, t in error.items())
            errors[h] = {
                "pilot_error": calibration,
                "late_error": test,
                "integrated_error": max(delta[:8]),
                "transfer_error": max(delta[8:]),
                "mass_error": max(error.values()),
            }
            if reveal["cut"] == 2:
                # Truly separate copies with direct charge questions and
                # the very same source preparation.
                query = {
                    s: light_score.meter(bins, i)[4]
                    for s, bins in blind["checks"].items()
                }
                gap = {s: abs(query[s] - a["mass"]) for s, a in loc["arrivals"].items()}
                assert all(
                    v < loc["arrivals"][s]["radius"] + 2e-8 for s, v in gap.items()
                )
                errors[h]["site_queries"] = max(gap.values())
                errors[h]["observed_T"] = query["T"]
        result.append({"errors": errors, "solver_gap": solver_gap, **current})
    return {
        "manifest_sha256": chart["manifest_sha256"],
        "inputs": {
            k: digest(HERE / (k + ".json"))
            for k in (
                "outer_space",
                "outer_echo",
                "outer_returns",
                "outer_shortcut",
                "outer_visit",
                "outer_follow",
                "outer_net",
                "outer_chart",
                "light_capture",
                "light_blind",
                "compass_source",
            )
        },
        "clips": tail,
        "sampling": sampling,
        "integration": bound(),
        "passages": result,
        "second_launch": followup(setup, raw),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
