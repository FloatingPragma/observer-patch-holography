"""Compare turns and independently dated returns at the very same radial words."""

from fractions import Fraction
from hashlib import sha256
import json
from math import atanh, sin

from . import read as turn
from ..returns import read as relay


def read():
    src = turn.HERE / "record.json"
    clock = relay.HERE / "record.json"
    turn_data = json.loads(src.read_bytes())
    times = json.loads(clock.read_bytes())
    assert times["command"] == turn_data["input_sha256"]
    assert turn_data["manifests"][times["run"]] == times["manifest"]
    dh = float(Fraction(turn_data["absolute_phase_error"]))
    tau = []
    bounds = []
    f = turn.pulse.frequency
    for run, prog in zip(turn_data["runs"][:2], times["programs"], strict=True):
        h = run["h"]
        assert run["owner"] == prog["setting_from"] and h == prog["h"]
        angle = next(x for x in run["comparisons"] if x["index"] == 1)
        steps = prog["orders"]["1234"]["active"]
        assert steps[-1]["free_age"] == steps[-1]["returned"]
        actual = prog["conjugate"]["1234"]
        assert actual["flags"] == ["2", "4"]
        assert actual["returns"] == [s["free_age"] for s in steps]
        assert abs(actual["signs"][1] - angle["x"]) < 1e-12
        assert abs(actual["signs"][-1]) < 1e-12
        assert abs(steps[1]["sign"] - angle["x"]) < 1e-12
        assert abs(steps[-1]["sign"]) < 1e-12

        def duration(h):
            r = sin(h / 2) ** 2
            return 4 * atanh(r / (2 - r))

        low, high = duration(h - dh), duration(h + dh)
        assert low < 4 * atanh(-3 * angle["half_angle_tangent"]) < high
        # Enclose the displayed command and the error interval with rationals.
        # sin(t) in [t-t³/6,t], atanh(x) in [x,x/(1-x²)].
        mid = Fraction(str(h))
        err = Fraction(turn_data["absolute_phase_error"])
        lft, rgt = (mid - err) / 2, (mid + err) / 2
        assert 0 < lft < rgt < 1
        lo2, hi2 = (lft - lft**3 / 6) ** 2, rgt**2
        z = hi2 / (2 - hi2)
        bounds.append((4 * lo2 / (2 - lo2), 4 * z / (1 - z**2)))
        tau.append(
            dict(
                edge=run["edge"],
                owner=run["owner"],
                elapsed=steps[-1]["free_age"],
                x=angle["x"],
                joint_y=angle["partner_x_at_home_y"],
                c_time_over_radius=[f(low), f(high)],
            )
        )
    assert tau[0]["elapsed"] == tau[1]["elapsed"]
    near, far = bounds
    assert 80994 * far[1] < 1000 * near[0] and 1000 * near[1] < 81006 * far[0]
    low, high = [v["c_time_over_radius"] for v in tau]
    assert low[0] > 80 * high[1] and low[1] < 82 * high[0]
    return dict(
        angular_sha256=sha256(src.read_bytes()).hexdigest(),
        clock_sha256=sha256(clock.read_bytes()).hexdigest(),
        comparisons=tau,
        near_over_far=[f(low[0] / high[1]), f(low[1] / high[0])],
        maximum_prompt_share_far=f(high[1] / low[0]),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
