"""Compare a frozen first-arrival inverse with subsequent detectors and the path survey."""

import json
from collections import Counter
from itertools import pairwise
from math import prod

from flint import ctx

from . import acquire as a
from .forward import forecast
from .solve import GUARD, calendar, paths, probability, window


def read(name):
    return json.loads((a.HERE / name).read_text())


def joint(reg, h, sender, j, flux):
    """Branching tree: an independent evaluation without propagating the amplitudes."""
    children, first, depth = paths(reg, h, sender)
    _, m = calendar(reg, h)
    root_visit = min(t for t in first.values() if t)
    branch = {sender: [sender]}
    ps = {}
    for x, panel in children.items():
        for _, y, k, sign in panel:
            branch[y] = [*branch[x], y]
            ps[y] = float(probability(j, sign * flux[k]))
    result = {}
    for y, road in branch.items():
        if y == sender:
            continue
        travel = prod(ps[u] ** 2 for u in road[1:])
        side = prod(
            1.0 - ps[u] for x in road for _, u, _, _ in children[x] if u not in road
        )
        result[y] = (root_visit + m * depth[y], travel * side)
    return result


def survey(reg):
    folder = a.HERE.parents[3] / "openwave/echo"
    src = a.stream.read_verified(
        "survey.json",
        "8f25c1afc21997f6be24f2600d18d419a986f8d4ae94ff9d99b10650326ff171",
        folder,
    )
    assert src["manifest"] == reg["sha256"] and src["sites"] == reg["sites"]
    links = {tuple(e[1:]) for e in reg["order"]}
    p = float(probability(4, 0))
    ds = src["distance"]
    sites = reg["sites"]
    result = Counter()
    for path, start, period, _, stop, change, joint_p, _, visits in src["returns"]:
        k = len(path) - 1
        assert all(tuple(sorted(pair)) in links for pair in pairwise(path))
        assert stop == start + k * period == change and k == visits
        assert abs(p ** (2 * k) - joint_p) < 1e-12
        result["registered_paths"] += 1
        if ds[sites.index(path[0])][sites.index(path[-1])] == k:
            result["shortest"] += 1
    return dict(result)


def evaluate():
    assert a.seal() == read("seal.json")
    tr, expected, held = (
        read(name + ".json") for name in ("train", "forecast", "held")
    )
    reg = tr["registration"]
    assert tr == json.loads(json.dumps(a.train()))
    assert expected == json.loads(json.dumps(forecast(tr)))
    assert held == a.held()
    _, levels = a.setup()
    n = reg["shots"]
    results = {}
    with ctx.workprec(144):
        for name, fields in levels.items():
            report = expected[name]
            assert fields == report["recovered"]
            total = Counter()
            errors = []
            single = Counter()

            def score(x, y, key, total=total, errors=errors):
                lo, hi = window(x, n)
                total[key] += 1
                total[key + "_misses"] += int(y > hi + GUARD or y < lo - GUARD)
                errors.append(abs(y - x / n))
                return lo - GUARD, hi + GUARD

            for h, suite in enumerate(held[name]):
                for ix, inv in enumerate(report["panels"][h]["single_settings"]):
                    single[str(ix + 3)] += sum(
                        len(v["levels"]) > 1 for v in inv.values()
                    )
                for ix, (obs, fresh) in enumerate(
                    zip(suite, report["direct"][h], strict=True)
                ):
                    s, j = reg["runs"][ix]
                    both = joint(reg, h, s, j, fields)
                    for u, v in zip(obs["echo"], fresh["echo"], strict=True):
                        assert u[:2] == v[:2]
                        target, stop = u[:2]
                        assert (
                            stop == both[target][0]
                            and abs(v[3] - both[target][1]) < 1e-12
                        )
                        for tag, x, y in zip(
                            ("prior", "joint", "marked", "unmarked"),
                            u[2:],
                            v[2:],
                            strict=True,
                        ):
                            score(x, y, tag)
                    alt = report["opposite"][h][ix]
                    for row in zip(
                        obs["later"], fresh["later"], fresh["erased"], alt, strict=True
                    ):
                        for x, y, erased, flipped in zip(*row, strict=True):
                            lo, hi = score(x, y, "later")
                            total["erased_misses"] += int(not lo <= erased <= hi)
                            mode = "colour" if j == 0 else "charged"
                            total[mode + "_flip_misses"] += int(not lo <= flipped <= hi)
            results[name] = {
                "ambiguous_of_28": dict(single),
                "work": report["electric_change"],
                "max_error": max(errors),
                **total,
            }
        return {
            "forecast_seal": a.stream.digest(a.HERE / "seal.json"),
            "held_sha256": a.stream.digest(a.HERE / "held.json"),
            "survey": survey(reg),
            "comparisons": results,
        }


if __name__ == "__main__":
    result = evaluate()
    with (a.HERE / "result.json").open("x") as f:
        f.write(json.dumps(result, indent=2) + "\n")
    print(result)
