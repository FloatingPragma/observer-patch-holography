"""Check two identical rim domains and a necessary condition for a common area."""

from fractions import Fraction as F
import json
from unittest.mock import patch

from . import measure as act
from model.candidate_laws.reciprocal_seam.openwave.row_28.light_area import paired, read

SITES = {0: 1597151106, 2: 1597151118}


def identify(old, new, i, rim, other):
    assert rim == other
    a = read.corners(old, rim)
    assert a == read.corners(new, other)
    owners = {u for u, _ in a}
    assert len(a) == len(owners) == 6 and SITES[i] in owners
    assert owners == set(act.survey.SOURCE[i])
    return sorted(map(list, a))


def harmonic(a, b):
    assert min(a, b) > 0
    return 2 * a * b / (a + b)


def compare():
    action = act.run()
    assert action == json.loads((act.HERE / "record.json").read_bytes())
    record = read.measure()
    assert record == json.loads(paired.INPUT.read_bytes())
    filters = paired.measure()
    assert filters == json.loads(paired.PATH.read_bytes())
    assert action["release"] == record["release"] == filters["release"]
    assert (
        action["manifests"] == record["manifests_sha256"] == filters["manifests_sha256"]
    )
    _, old, cols, _, _ = act.geometry(None)
    new = dict(json.loads(read.PORTS.read_bytes()))
    assert all(new[u] == row for u, row in old.items())
    with patch.object(read.survey, "DEPTH", read.DEPTH):
        extended, counts, _ = read.survey.chart(new.__getitem__)
    corners = {str(i): identify(old, new, i, cols[i], extended[i]) for i in SITES}
    assert not set(map(tuple, corners["0"])) & set(map(tuple, corners["2"]))
    # Repeat both action responses on the larger aperture, including every
    # off-target launch touching any of the five calibrated magnetic faces.
    coeff = {}
    for a in action["commissioned"]:
        d = {(u, v): x for u, v, x in a["impulse"]}
        peer = tuple(a["reader"])
        response = act.first(extended, counts, d)[peer]
        assert response == F(a["mean_change"])
        j, m = act.infer(extended, d, F(a["phase"]), peer, response)
        assert j == a["face"] and m == F(a["magnetic_hessian"])
        coeff[j] = m
    electric = F(action["electric"])
    magnetic = sum(coeff[j] for j in SITES)
    floor = 3 / (electric * magnetic)
    assert floor == F(27, 28)
    windows = {s["face"]: s["windows"] for s in filters["sites"] if F(s["weight"]) == 1}
    assert windows.keys() == SITES.keys()
    bounds = {}
    # 3.141592 < pi < 3.141593. No floating-point threshold decisions.
    for width in ("16", "32", "64"):
        x, y = [list(map(F, windows[i][width]["interval_over_pi"])) for i in SITES]
        if width == "16":
            assert y[1] < 0
            continue
        lo = harmonic(x[0], y[0]) * F(3141592, 10**6)
        hi = harmonic(x[1], y[1]) * F(3141593, 10**6)
        if width == "32":
            assert (3 * hi) ** 2 < 3 * floor**2
        else:
            assert lo**2 > 3 * floor**2
        bounds[width] = [lo * 10**6 // 1, -(-hi * 10**6 // 1)]
    return dict(
        corners=corners,
        electric=str(electric),
        opposite_flux=str(magnetic),
        lower_in_sqrt3=str(floor),
        harmonic_millionths=bounds,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(compare(), indent=2))
