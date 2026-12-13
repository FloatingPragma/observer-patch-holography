"""Signed recoil on a momentum mixture. All inputs are detector probabilities."""

from hashlib import sha256
import json
from pathlib import Path

from sympy import Rational, expand, simplify, sqrt


SOURCE = Path(__file__).resolve().parents[1] / "catalogue_balance"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
PANEL = "ac0fa117a072cc47a12879da088435fbb7a0c3e87e9385e0bf8fbde730d8feaa"
EPS = Rational(1, 10**10)


def offset(w1, w2, d1, d2):
    """w and d are sign-averaged changes in the first two energy moments."""
    denominator = 2 * (4*w1 - w2)
    if denominator == 0:
        raise ValueError("Unresolved energy origin")
    return simplify((d2 - 4*d1) / denominator)


def moment(histogram, power, zero):
    return expand(sum(prob * (energy + zero)**power for energy, prob in histogram))


def recover(idle, axes):
    """Exact (reading, probability) tables. Each axis has signed keys ±1, ±2, ±3.

    The first axis fixes the common energy origin. Only three orthogonal axes
    in the declared three-dimensional chart give the full invariant.
    """
    if not 1 <= len(axes) <= 3 or any(set(axis) != {-3, -2, -1, 1, 2, 3} for axis in axes):
        raise ValueError("Incomplete signed panels")
    tables = [idle] + [hist for axis in axes for hist in axis.values()]
    for hist in tables:
        if sum(p for _, p in hist) != 1 or any(p < 0 for _, p in hist):
            raise ValueError("Invalid probability table")

    def change(axis, n, power, zero=0):
        return expand((moment(axis[n], power, zero) + moment(axis[-n], power, zero))/2
                      - moment(idle, power, zero))

    z = offset(*(change(axes[0], n, power) for power in (1, 2) for n in (1, 2)))
    if any(h + z < 0 for hist in tables for h, p in hist if p):
        raise ValueError("Negative total energy")
    initial = moment(idle, 2, z)
    components = []
    for axis in axes:
        s = change(axis, 1, 2, z)
        if s <= 0:
            raise ValueError("No resolved kick")
        t = change(axis, 1, 4, z)
        component = simplify((t - 2*s*initial - s**2)/(4*s))
        signed = moment(axis[1], 2, z) - moment(axis[-1], 2, z)
        if component < 0 or signed**2 > 16*s*component:
            raise ValueError("Impossible momentum moments")
        for n in (2, 3):
            if simplify(change(axis, n, 2, z) - n**2*s) != 0:
                raise ValueError("Second moment fails the held kick")
            if simplify(moment(axis[n], 2, z) - moment(axis[-n], 2, z) - n*signed) != 0:
                raise ValueError("Signed kick difference fails")
            if simplify(change(axis, n, 4, z) - n**2*t - (n**4 - n**2)*s**2) != 0:
                raise ValueError("Fourth moment fails the held kick")
        components.append(dict(kick_squared=s, momentum_squared=component, fourth=t))
    remainder = simplify(initial - sum(row["momentum_squared"] for row in components))
    if remainder < 0:
        raise ValueError("Negative invariant square")
    rest = sqrt(remainder) if len(axes) == 3 else None
    if rest is not None and any(h + z < rest for hist in tables for h, p in hist if p):
        raise ValueError("Energy below the inferred rest line")
    return dict(offset=z, initial_squared=initial, axes=components,
                remaining_squared=remainder, rest_energy=rest)


def free_control():
    """Planted three-dimensional free particles, unequal weights and nonzero drift."""
    def histogram(i, n):
        rows = []
        for vector, weight in (((-1, 0, 1), 1), ((1, 2, 0), 3)):
            p = list(vector)
            p[i] += n*(i+1)
            rows.append((sqrt(4 + sum(x*x for x in p)) - Rational(1, 2), Rational(weight, 4)))
        return rows
    return histogram(0, 0), [{n: histogram(i, n) for n in (-3, -2, -1, 1, 2, 3)}
                             for i in range(3)]


def guide(readings, g):
    """Use the archived replica probabilities and the commissioned stationary preparation."""
    a, b, c = Rational(1, 2)+g, Rational(5, 4)+2*g, 1+g

    def read(n):
        row = readings[str(n)]
        p, q, r = map(Rational, row["occupied"])
        left, right = map(Rational, row["odd"])
        if abs(p+q+r-1) > 3*EPS or not all(0 <= v <= 1 for v in (p, q, r, left, right)):
            raise ValueError("Invalid detector probabilities")
        return p, q, r, (p+q)/2-left, (q+r)/2-right

    # At zero kick, stationarity and c-a=1/2 give Re rho_02 = x-y.
    *_, x, y = read(0)
    cosine = (1, Rational(1, 2), Rational(-1, 2), -1)

    def moments(n):
        p, q, r, u, v = read(n)
        first = a*p+b*q+c*r-u-v
        second = (a*a*p+b*b*q+c*c*r+(p+2*q+r)/4
                  -(a+b)*u-(b+c)*v+(x-y)*cosine[abs(n)]/2)
        return first, second

    idle = moments(0)
    changes = [tuple((plus+minus)/2-base for plus, minus, base in
                     zip(moments(n), moments(-n), idle, strict=True)) for n in (1, 2, 3)]
    (w1, d1), (w2, d2), (w3, d3) = changes
    z = offset(w1, w2, d1, d2)
    s = d1+2*z*w1
    residual = d3-9*d1+2*z*(w3-9*w1)

    # Worst-case error from rounding each input probability, with exact guide settings.
    ew = 2*EPS*(a+b+c+4)
    ed = 2*EPS*(a*a+b*b+c*c+3+2*(a+2*b+c))
    denominator = abs(2*(4*w1-w2))-10*ew
    if denominator <= 0:
        raise ValueError("Energy origin unresolved at input precision")
    ez = (5*ed+10*ew*abs(z))/denominator
    es = ed+2*(ew*abs(z)+ez*(abs(w1)+ew))
    er = 10*ed+2*(10*ew*abs(z)+ez*(abs(w3-9*w1)+10*ew))
    # At g=0 the uniform Rayleigh quotient bounds the lowest populated line.
    # At g=8 the initial mean bounds it. The launch at A populates every line.
    bound = Rational(1, 4) if g == 0 else a
    return dict(load=g, offset=z, offset_error=ez, kick_squared=s, kick_error=es,
                residual=residual, residual_error=er, lowest_upper=bound+z+ez,
                changes=changes, rest_energy=None)


def catalogue():
    panel = (SOURCE / "impulse.json").read_bytes().replace(b"\r\n", b"\n")
    if sha256(panel).hexdigest() != PANEL:
        raise ValueError("Wrong detector panel")
    data = json.loads(panel, parse_float=str)
    if (data["manifest"] != MANIFEST or data["release"] != "20261203-electric-seams-v1"
            or data["run"] != "level202-r7904" or data["owners"] != [1553752664, 1553752667, 1553752665]):
        raise ValueError("Wrong source")
    for key in ("route", "listeners"):
        raw = (SOURCE / (key+".json")).read_bytes().replace(b"\r\n", b"\n")
        doc = json.loads(raw)
        if (sha256(raw).hexdigest() != data["inputs"][key] or doc["manifest"] != MANIFEST
                or doc["lead"] != 79044661257994):
            raise ValueError("Wrong preparation")
        if key == "route":
            lead, = [r for r in doc["selected"] if r["id"] == doc["lead"]]
            if (lead["offsets"][:4] != [1553752664, 1553752688, 1553752667, 1553752665]
                    or (lead["sharpThirds"], lead["birthThirds"], lead["firstOut"]) != (-3, 0, 3)):
                raise ValueError("Wrong charge or receiver")
        else:
            writes = [doc["arms"][arm]["writes"] for arm in ("park", "one", "two")]
            if writes != [[0, 0, 0], [0, 3, 0], [0, 3, 3]]:
                raise ValueError("Wrong guide energies")
    if [p["load"] for p in data["preparations"]] != [0, 8]:
        raise ValueError("Missing guide control")
    return [guide(p["arms"]["stationary"]["readings"], p["load"]) for p in data["preparations"]]


if __name__ == "__main__":
    control = recover(*free_control())
    print("Planted free control", control)
    if control["rest_energy"] != 2 or control["offset"] != Rational(1, 2):
        raise SystemExit("Incorrect control")
    for row in catalogue():
        print("Guide", {k: float(v) for k, v in row.items() if k not in ("changes", "rest_energy")})
        if (row["lowest_upper"] >= 0 or row["kick_squared"] <= row["kick_error"]
                or row["residual"] + row["residual_error"] >= 0):
            raise SystemExit("Unresolved guide comparison")
