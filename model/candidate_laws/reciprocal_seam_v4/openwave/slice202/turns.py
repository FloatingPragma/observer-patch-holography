"""Exclude extra complete turns from the charge probabilities up to a stated bound."""

from hashlib import sha256
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext

HERE = Path(__file__).resolve().parent
iv = MPIntervalContext()
iv.dps = 40
E = iv.mpf(["-.0001", ".0001"])
LIMIT = 1200


def inverse(p, q):
    p = iv.mpf(p) + E
    ratio = (iv.mpf(q) + E - iv.mpf("0.5")) / p
    k = iv.sqrt(1 + ratio**2)
    s = iv.sqrt(p) * k
    assert 0 < s and s < 1
    angle = iv.atan2(s, iv.sqrt(1 - s * s))
    # Every allowed g belongs to one of these outward enclosures.
    j = 0
    result = []
    while True:
        left = (j * iv.pi + angle) / k
        right = ((j + 1) * iv.pi - angle) / k
        if left > LIMIT:
            return result
        if result:
            assert result[-1] < left
        assert left < right
        result.extend([left, right])
        j += 1


def intersections(xs, ys):
    i = j = 0
    while i < len(xs) and j < len(ys):
        if xs[i] < ys[j]:
            i += 1
        elif ys[j] < xs[i]:
            j += 1
        else:
            yield i, j
            if xs[i].b < ys[j].b:
                i += 1
            else:
                j += 1


def forward(g, r):
    k = iv.sqrt(1 + r * r)
    p = (iv.sin(g * k) / k) ** 2
    return p, iv.mpf(".5") + r * p


def result():
    raw = (HERE / "intrinsic.json").read_bytes()
    data = json.loads(raw)

    def pair(f):
        if f == 1:
            row = data["held"]["registered"]
        else:
            ref, source = (f, "original") if f >= -1 else (-3 - f, "mirrored")
            row = data["panels"][f"0,0,{ref}"][source]["isolated"]
        return row["sharp"][1], row["strict"]

    a, b = [inverse(*pair(f)) for f in (-1, 0)]
    assert list(intersections(a, b)) == [(0, 0)]
    assert a[0] > iv.mpf(".78528") and a[0] < iv.mpf(".78552")
    assert iv.pi / 4 in a[0] and iv.pi / 4 in b[0]
    # An alternative generator with an affine detuning and a much longer exposure.
    alternative = ["1254.0870338541042", "0.017588060348529746", "0.053051124165659075"]
    g, minus_one, w = map(iv.mpf, alternative)
    table = []
    for f in (-1, 0, 1, -2, -3):
        x = pair(f)
        reg = forward(iv.pi / 4, (2 * f + 3) / (18 * iv.pi))
        alt = forward(g, w + f * (w - minus_one))
        assert all(abs(z - y) < 1e-14 for z, y in zip(reg, x, strict=True))
        if f in (-1, 0, 1):
            assert all(
                abs(z - y) < iv.mpf(".00005") for z, y in zip(alt, x, strict=True)
            )
        else:
            assert abs(alt[0] - reg[0]) > iv.mpf(".006")
        table.append(
            dict(
                field=f,
                registered=list(x),
                alternative=[round(float(v.mid), 12) for v in alt],
            )
        )
    return dict(
        source_sha256=sha256(raw).hexdigest(),
        manifest_sha256=data["manifest_sha256"],
        owners=data["held"]["owners"],
        limit=LIMIT,
        error=0.0001,
        branch_counts=[len(a), len(b)],
        overlaps=[[0, 0]],
        common_enclosure=[0.78528, 0.78552],
        alternative_g_r_minus_one_r_zero=alternative,
        probabilities=table,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Requires assertions")
    print(json.dumps(result(), indent=2))
