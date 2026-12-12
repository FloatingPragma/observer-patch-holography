"""Four electric responses on a proposed spatial geodesic, using exact arithmetic."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import acos, sqrt
from pathlib import Path
import sys

from ...central_capacity import measure as source

HERE = Path(__file__).resolve().parent
HOME = HERE / "record.json"
PORTS = HERE.parents[1] / "lapse_line/readings.json"
PORT_HASH = "4f106fca63bd3a7be9ad4dc9db41703f9f65d2aca9b79f655fa0d6f46f9fba82"
LAST = 23


def ratio(rows):
    def det(i, j):
        a, b = rows[i]
        c, d = rows[j]
        return a * d - b * c

    den = det(0, 1) * det(2, 3)
    return Q(det(0, 2) * det(1, 3), den) if den else None


def planck_control():
    # d = one Planck length only in this sensitivity control.
    count = 20 * 4**202
    pixel = Q("1.6309682414")
    lo, hi = (4 * pi / (count * pixel) for pi in (Q(333, 106), Q(355, 113)))
    assert hi < 1
    assert Q("3.729e-122") < 4 * lo * (1 - hi / 6) ** 2 < 4 * hi < Q("3.730e-122")
    return dict(
        level=202,
        pixel=str(float(pixel)),
        d_in_Planck_lengths=1,
        four_minus_ratio_between=["3.729e-122", "3.730e-122"],
    )


def run():
    raw = PORTS.read_bytes()
    assert sha256(raw).hexdigest() == PORT_HASH
    line = json.loads(raw)
    material = source.RAW.read_bytes()
    pin = sha256(material).hexdigest()
    assert (
        pin
        == line["inputs_sha256"][
            "openwave/row_28/comoving_echo/shared_order/material-neighbours.json"
        ]
    )
    sample = json.loads(material)
    assert line["manifests_sha256"] == sample["manifests_sha256"]
    assert line["release"] == sample["release"] == "20261203-electric-seams-v1"
    taps = {name: line["ports"][name] for name in "RBAL"}
    gaps = {
        k: line["analysis"]["stamps"][k] for k in ("RB", "RA", "RL", "BA", "BL", "AL")
    }
    assert list(gaps.values()) == [1, 2, 3, 1, 2, 1]
    graph, seams, rings, rim, c, k, blocked = source.survey(sample)
    assert blocked == 14
    stocks, base = source.calibration(graph, seams, rings, rim, c, k)
    turns = [(0, 1), (1, 0), (-1, 0), (0, 0)]
    fields = [source.write(graph, seams, rings, base, stocks, w) for w in turns]
    bank = []
    for n in range(LAST + 1):
        rows = []
        for a, b in taps.values():
            assert source.edge(a, b) in rim
            v = [field.read(a, b) for field in fields]
            assert all(
                entry == -field.read(b, a)
                for entry, field in zip(v, fields, strict=True)
            )
            right, left, flip, parked = v
            assert left + flip == 2 * parked
            rows.append((right - parked, left - parked))
        x = ratio(rows)
        item = dict(
            n=n,
            rows=[[str(p), str(q)] for p, q in rows],
            X=str(x) if x is not None else None,
        )
        if x is not None and 1 < x < 4:
            item["Lambda_d_squared"] = float(
                f"{3 * acos(sqrt(float(x)) / 2) ** 2:.10g}"
            )
        bank.append(item)
        if n < LAST:
            for field in fields:
                field.step()
    return dict(
        release=sample["release"],
        manifests=sample["manifests_sha256"],
        port_hash=PORT_HASH,
        survey_hash=pin,
        stations=taps,
        first_responses=gaps,
        winding_homes=list(reversed(source.HOMES)),
        delays=bank,
        control=planck_control(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    report = run()
    if sys.argv[1:] == ["--write"]:
        HOME.write_text(json.dumps(report, indent=2) + "\n")
    else:
        assert report == json.loads(HOME.read_bytes())
