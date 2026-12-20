"""Read one local load per bit. Audit propagation separately with shared records."""

import json
import numpy as np
from flint import arb, ctx
from ...unison_reply import front, packet
from . import round_runs as source, runs, meeting, patch, ratio


def bit(word):
    """The only decoder input is the observer's own last contact code."""
    return int(int(word) // 3 % 3 == 0)


def changed_at(x, y, k, edge):
    """First delivered difference. Compare all earlier active fields and signs."""
    i, t, h = x
    j, u, g = y
    for key in ("level", "faces", "neighbors", "ballots", "initial_loads"):
        if i[key] != j[key]:
            raise ValueError("changed apparatus")
    for a, b in [(front._words(i), front._words(j)), (h, g)] + [
        (t[ch], u[ch]) for ch in t
    ]:
        np.testing.assert_array_equal(a[:k], b[:k])
    np.testing.assert_array_equal(i["stop_flags"][: k + 1], j["stop_flags"][: k + 1])
    np.testing.assert_array_equal(t["lab"][k], u["lab"][k])
    for p, q in (("lo", "hi"), ("hi", "lo")):
        np.testing.assert_array_equal(np.flatnonzero(t[p][k] != u[p][k]), [edge])
        if t[p][k, edge] != u[q][k, edge]:
            raise ValueError("not a swap")


def paths(arm):
    i, t, h = arm
    post = front._words(i)
    forecast = meeting.forecast(i, t)
    if forecast["ledger"]["V"]["origin"] != 1 or len(h) <= 3:
        raise ValueError("wrong opening")

    def segment(write):
        return [[a, b] for k, a, b in forecast["V"]["legs"] if k == write]

    return dict(
        received_12=bit(post[1, 12, -1]),
        received_1=bit(post[2, 1, -1]),
        codes_12=post[1, 12].tolist(),
        codes_1=post[2, 1].tolist(),
        request=segment(2),
        answer=segment(3),
        settlement=len(h),
        last_detector=forecast["V"]["home"],
    )


def geometry(faces):
    cert = json.loads((runs.HERE / "patch.json").read_bytes())
    if cert["chart"] != packet.digest(patch.CHART) or cert[
        "bearing_archive"
    ] != packet.digest(patch.DATA):
        raise ValueError("wrong chart")
    with np.load(patch.DATA, allow_pickle=False) as data:
        if faces != packet.unpack(data, "sweep-0")[0]["faces"]:
            raise ValueError("different chart")
    gram = np.array(json.loads(patch.CHART.read_bytes())["gram"])
    c = 1 / np.sqrt(5)
    v = gram[np.ix_(faces[1], faces[12])]
    if v.max() > -c + 1e-13:
        raise ValueError("not opposite")
    for home in (1, 12):
        block = gram[np.ix_(faces[home], faces[home])]
        np.testing.assert_allclose(block, np.eye(3) * (1 - c) + c, atol=1.0e-13, rtol=0)
    with ctx.workprec(128):
        e = arb("1e-12")
        c = 1 / arb(5).sqrt()
        to_deg = 180 / arb.pi()
        alpha = (-c + e).acos() * to_deg
        err = 2 * e / (1 + c)
        beta = (((arb.pi() * 4 / 5).cos() - err) / (1 - err)).acos() * to_deg
        gamma = ((arb("0.5") + err) / (1 - err)).acos() * to_deg
        if not gamma < alpha < beta:
            raise ValueError("wrong comparison angles")
        common = 2 * alpha / (beta - gamma)
        return dict(
            corners=[faces[1], faces[12]],
            cosines=v.tolist(),
            min_angle_deg=ratio.bounds(alpha)[0],
            prompt_lower=ratio.bounds(4 * alpha / beta)[0],
            common_delay_lower=ratio.bounds(common)[0],
            differential_delay_needed=ratio.bounds(1 - 2 / common)[0],
        )


def report():
    arms = dict(source.load())
    for b in (0, 1):
        changed_at(arms[f"0-{b}"], arms[f"1-{b}"], 1, source.start_edge(source.OUT))
        changed_at(arms[f"{b}-0"], arms[f"{b}-1"], 2, source.start_edge(source.BACK))
    rows = {key: paths(arm) for key, arm in arms.items()}
    return dict(
        receipt=packet.digest(source.BOOK),
        records=packet.digest(source.DATA),
        radar=packet.digest(runs.HERE / "patch.json"),
        station_1_budget=2,
        geometry=geometry(arms["1-1"][0]["faces"]),
        arms=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
