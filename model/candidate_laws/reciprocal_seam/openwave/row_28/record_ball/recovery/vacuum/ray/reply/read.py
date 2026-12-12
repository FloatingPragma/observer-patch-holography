"""Use a weak arrival to send an electric return toward source 71."""

from fractions import Fraction as Q
from pathlib import Path
from math import sin, exp
import argparse
import json
from ..transfer.ground.scale import read as scale

HERE = Path(__file__).resolve().parent


def responses(c, j, k, n):
    # Impulse response in exact free field counts.
    e = [0] * len(c)
    e[j] = 1
    b = [0] * len(c[0])
    faces = [[(i, int(s)) for i, s in enumerate(row) if s] for row in c.T]
    edges = [[(i, int(s)) for i, s in enumerate(row) if s] for row in c]
    out = [Q(e[k])]
    for t in range(1, n + 1):
        b = [
            9 * a - sum(e[i] * s for i, s in face)
            for a, face in zip(b, faces, strict=True)
        ]
        e = [
            9 * a + sum(b[i] * s for i, s in edge)
            for a, edge in zip(e, edges, strict=True)
        ]
        out.append(Q(e[k], 9**t))
    return out


def record(root=None):
    pp = scale.HERE / "record.json"
    prior = json.loads(pp.read_bytes())
    assert json.loads(json.dumps(scale.audit(root))) == prior
    _, _, c = scale.ground.setup()
    field = json.loads((scale.ground.HERE / "record.json").read_bytes())
    rows = []
    for s, p in zip(prior["stations"], field["passive"], strict=True):
        j = s["edge"]
        n = s["field_age"]
        forward = responses(c, 71, j, n + 2)
        back = responses(c, j, 71, n + 2)
        assert forward == back
        assert not any(back[:n]) and back[n] != 0
        d = -3 * forward[n]
        assert abs(float(d) - s["field"]) < 1e-10
        hit = scale.tr.ball.swap_term(5, 3, d - 2)
        assert (hit.left, hit.right, hit.flux) == (3, 5, d + 2)
        r0, _, r1 = s["rates"]
        rate = exp(-2 * p["variance"] / 729) * sin(2 * float(d) / 27) / 6
        assert abs(rate - (r1[1] - r0[1])) < 2e-14
        echo = 4 * float(back[n]) * rate
        assert echo < -2.7e-7
        rows.append(
            dict(
                contact=j,
                outward_lower_to_upper=str(d),
                first=n,
                fraction_change=rate,
                transfer_back=str(back[n]),
                counts_for_return=2 * n,
                launch_difference=4 * rate,
                sender_double_difference=echo,
                wrong_endpoint=-echo,
                two_extra_waits=2 * n + 2,
            )
        )
    a, b = rows
    assert a["two_extra_waits"] == b["counts_for_return"]
    assert abs(a["fraction_change"]) > 8 * abs(b["fraction_change"])
    return dict(
        release=prior["release"],
        manifest_sha256=prior["manifest"],
        calibration_sha256=scale.ground.ray.marker.digest(pp),
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    print(json.dumps(record(ap.parse_args().mounted), indent=2))
