"""A lower bound on an interior clock rate, conditional on the radar interpretation."""

import json
import numpy as np
from flint import arb, ctx
from ..watch import patch
from ..watch.ratio import bounds
from ...unison_reply import packet
from . import runs, alternatives as alt, flow

# Retrospective chain through opposite patches, minimizing the unit-lapse
# upper distance. An explicit path suffices. No optimality assumption.
CHAIN = (4, 3, 2, 9, 18, 13, 14)


def lower(row):
    return row["result"]["total"][0]


def chain(rows):
    terms = []
    for a, b in zip(CHAIN, CHAIN[1:]):
        key, r = max(
            ((k, r) for k, r in rows.items() if {a, b} == {r["origin"], r["mid"]}),
            key=lambda x: lower(x[1]),
        )
        tau = arb(lower(r))
        terms.append(
            dict(
                key=key,
                origin=r["origin"],
                mid=r["mid"],
                lower=lower(r),
                upper_at_one=bounds((1 - (tau / 2) ** 2).sqrt())[1],
            )
        )
    total = sum(arb(t["upper_at_one"]) for t in terms)
    squares = sum(arb(t["lower"]) ** 2 for t in terms)
    return terms, total, squares


def limits(total, squares, angle_ratio):
    n = arb(len(CHAIN) - 1)
    return dict(
        peak_lower=bounds((squares / (4 * (n - angle_ratio**2 / n))).sqrt())[0],
        latency_lower=bounds(1 - total / angle_ratio)[0],
    )


def spread(r):
    a, b = r["out"], r["back"]
    return max(a[1] - b[0], b[1] - a[0])


def clock_comparison(faces, g, rows):
    # Compare the same two angular separations for all wall radii.
    near, far = rows["202612387"], rows["202612278"]

    def centre(r):
        a, b = r["origin"], r["mid"]

        def product(i, j):
            return g[np.ix_(faces[i], faces[j])].sum()

        return product(a, b) / np.sqrt(product(a, a) * product(b, b))

    np.testing.assert_allclose(
        [centre(near), centre(far)], [np.sqrt(5) / 3, 1 / 3], atol=1e-13, rtol=0
    )
    B = arb(8).sqrt().sinh() / arb(8).sqrt()
    gap = (arb(5).sqrt() - 1) / 3
    a, b = near["result"], far["result"]
    if max(spread(a), spread(b)) >= 0.02:
        raise ValueError("timing offset")
    basic = max(a["out"][1], a["back"][1]) - min(b["out"][0], b["back"][0])
    mean = (arb(a["total"][1]) - b["total"][0]) / 2
    steps = [bounds((arb(basic) * B / gap).sqrt())[1]]
    if steps[0] >= 0.1:
        raise ValueError("radius")
    for _ in range(3):
        r = arb(steps[-1])
        E = (1 + 4 * r**2) ** 2 / (1 - (2 * r / arb(".99")) ** 2).sqrt()
        upper = mean + (E - 1) * (arb(spread(a)) + spread(b)) / 4
        steps.append(bounds((upper * B / gap).sqrt())[1])
    return dict(
        near=[near["origin"], near["mid"]],
        far=[far["origin"], far["mid"]],
        near_spread=spread(a),
        far_spread=spread(b),
        radius_upper=steps,
    )


def report():
    rows = alt.data()
    source, faces, seams, g = patch.read()
    for seed, a, b, (i, t, h) in runs.panel():
        r = rows[str(seed)]
        if faces != i["faces"] or (a, b) != (r["origin"], r["mid"]):
            raise ValueError("calibration")
    with ctx.workprec(144):
        patch.check(g, faces, seams)
        angles = flow.geometry(faces, g, seams)["opposite"]
        z = arb(angles["common_lower"]) / 2
        if not z > 1:
            raise ValueError("radar angles")
        terms, total, squares = chain(rows)
        best = rows["202612387"]
        if best["jacobian"][0] <= 0.07 or any(
            not 0.9998 < best["result"][k][0] <= 1 <= best["result"][k][1] < 1.0002
            for k in ("out", "back")
        ):
            raise ValueError("ideal inverse")
        # Retrospective example of two small geometries at the instrument's
        # resolution. Neither setting uses hidden true detector probabilities.
        held = json.loads((runs.HERE / "check.json").read_bytes())
        if held["forecast"] != packet.digest(alt.FORECAST):
            raise ValueError("independent angle report")
        margin = min(
            min(p[0] - lo, hi - p[1])
            for key, r in rows.items()
            for p, (lo, hi) in zip(
                r["thresholds"],
                r["training"] + [held["rows"][key]["held"]],
                strict=True,
            )
        )
        if not margin > 1e-8:
            raise ValueError("threshold control")
        return dict(
            receipt=packet.digest(alt.FORECAST),
            angular=angles,
            launches=source["launches"],
            chart=source["chart"],
            chain=terms,
            sum_square_lower=bounds(squares)[0],
            distance_at_one=bounds(total)[1],
            monotone=limits(total, squares, arb(1)),
            concave=limits(total, squares, z),
            regular_ball=clock_comparison(faces, g, rows),
            ideal_detector=best["origin"],
            minimum_margin=margin,
            measured=packet.digest(runs.HERE / "check.json"),
        )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
