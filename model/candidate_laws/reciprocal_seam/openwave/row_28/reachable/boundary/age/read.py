"""Recover an unannounced launch age and the signed area fraction from one rim."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.row_28.reachable.boundary import (
    read as reach,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.light_area.collective import (
    pilot,
)

HERE = Path(__file__).resolve().parent
loop = reach.loop


def coefficients(p):
    """Multiply p(2−z−1/z) by z^d by Horner evaluation."""
    out = [p[-1]]
    for a in reversed(p[:-1]):
        nxt = [Q(0)] * (len(out) + 2)
        for i, v in enumerate(out):
            nxt[i] -= v
            nxt[i + 1] += 2 * v
            nxt[i + 2] -= v
        nxt[len(nxt) // 2] += a
        out = nxt
    result = [v / out[0] for v in out]
    assert result == result[::-1] and result[-1] == 1
    return result


def calibrate(echo, p):
    # The local squared residual certifies a global annihilator for the rim.
    if p[0] == 0 or len(echo) != 2 * len(p) - 1:
        raise ValueError("incomplete calibration")
    loop.check(echo, p)
    return coefficients(p)


def area(series, p, rim):
    m = loop.moments(series[: len(p) - 1])
    return sum(v * u for v, u in zip(p[1:], m, strict=True)) / (9 * p[0] * rim)


def decode(block, p, rim, budget):
    """No area of the remote patch or actual appointment enters this inversion."""
    coeff = coefficients(p)
    d = len(p) - 1
    if len(block) != 2 * d or not any(block):
        raise ValueError("missing or silent window")
    # Store previous readings at negative offsets from the first retained one.
    seq = dict(enumerate(block))
    back = {i: Q(1) for i in seq}
    row = [Q(1)] + [Q(0)] * (2 * d - 1)
    separation = None
    for age in range(budget + 1):
        for n in range(-1 if age == 0 else -age - d, -age - d - 1, -1):
            seq[n] = -sum(v * seq[n + i] for i, v in enumerate(coeff[1:], 1))
            # Companion update of the exact row mapping the retained
            # readings to this earlier sample. Keep its absolute row sum.
            row = [
                a - row[0] * b for a, b in zip(row[1:] + [Q(0)], coeff[1:], strict=True)
            ]
            back[n] = sum(map(abs, row))
        gaps = [
            abs(seq[-age - i - 1] - seq[-age + i])
            / (back[-age - i - 1] + back[-age + i])
            for i in range(d)
        ]
        if not any(gaps):
            samples = [seq[-age + i] for i in range(d)]
            return age, area(samples, p, rim), separation
        separation = max(gaps) if separation is None else min(separation, max(gaps))
    raise ValueError("no release in search interval")


def digest(values):
    return sha256((" ".join(map(str, values)) + "\n").encode()).hexdigest()


def trial(level):
    c = reach.charts(level)
    i = 1
    assert any(0 in c.seams[e] for e in c.curl[i])
    p = loop.polynomial(c.curl, c.areas, len(c.seams))
    assert sum(p) != 0
    d = len(p) - 1
    launches = [
        ({max((j for j in range(c.faces) if j != i), key=c.areas.__getitem__): 1}, 37),
        ({j: -1 for j in range(c.faces) if j != i and j % 2 == 0}, 58),
    ]
    # Compare the launches directly on independent copies. The decoder sees
    # only the local calibration and 2d consecutive signed observations.
    echo = [r[0] for r in loop.readbacks(c.curl, c.areas, {i: 1}, [i], 2 * d)]
    calibrate(echo, p)
    result = []
    for launch, start in launches:
        response = [
            r[0]
            for r in loop.readbacks(c.curl, c.areas, launch, [i], start + 2 * d - 1)
        ]
        block = response[start:]
        delay, fraction, gap = decode(block, p, c.areas[i], 64)
        assert delay == start
        assert fraction == sum(c.areas[j] * v for j, v in launch.items()) / sum(c.areas)
        # If all measurements in the retained block have error <= 10^-digits
        # and calibration is exact, normalized reflection residuals at the
        # correct centre are <= 10^-digits. Earlier searches are separated.
        digits = 1
        while gap <= 2 * Q(1, 10**digits):
            digits += 1
        result.append(
            dict(
                launch=[[j, v] for j, v in launch.items()],
                decoded_age=delay,
                signed_share=str(fraction),
                window_sha256=digest(block),
                sufficient_decimal_places_for_age=digits,
            )
        )
    return dict(
        level=level,
        rim=i,
        owners=sorted({u for e in c.curl[i] for u in c.seams[e]}),
        rim_weight=str(c.areas[i]),
        echo_length=len(echo),
        echo_sha256=digest(echo),
        polynomial_sha256=digest(p),
        retained=2 * d,
        examples=result,
    )


def local(root=None):
    src, cols, n, _, _, rows, graph, parts, _ = pilot.geometry(root)
    # These unserved owners have all three absent incidences. Every
    # completion of the fixed wiring contracts all their corners.
    isolated = sorted(set(rows) - set(graph))
    assert len(isolated) == 9
    assert all(all(s == 3 for v, j, s in rows[u]) for u in isolated)
    merged = [u for u in isolated if len(parts.get(u, {})) == 3]
    assert merged and all(len(set(parts[u].values())) == 1 for u in merged)
    # A witness with its own return path suffices without the isolated owners.
    path = [
        pilot.HOME,
        1597151106,
        1597150785,
        1597150787,
        1597150784,
        1597172096,
        1597172480,
        1597172483,
        1597172482,
    ]
    for a, b in zip(path, path[1:]):
        assert b in graph[a] and a in graph[b]
        assert any(v == b and s == 0 for v, _, s in rows[a])
        assert any(v == a and s == 0 for v, _, s in rows[b])
    witness = path[-1]
    assert sorted(s for _, _, s in rows[witness]) == [0, 3, 3]
    assert parts[witness] == {0: 14, 1: 14, 2: 14}
    assert pilot.HOME in {v for e in cols[2] for v in e}
    assert n[2] == n[0] == 6
    assert not (cols[2].keys() & cols[0].keys())
    return dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        ports_sha256=src["ports_sha256"],
        report_path_from_home=path,
        witness_ports=rows[witness],
        witness_face=parts[witness][0],
        isolated=isolated,
        merged=[[u, next(iter(parts[u].values()))] for u in merged],
        rim=2,
        source=0,
        receiver=pilot.HOME,
    )


def record(root=None):
    assert (
        sha256((loop.RUNS / "manifest.json").read_bytes()).hexdigest() == loop.MANIFEST
    )
    return dict(
        complete_manifest_sha256=loop.MANIFEST,
        level202=local(root),
        complete=[trial(i) for i in [1, 2]],
    )


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    print(json.dumps(record(ap.parse_args().mounted), indent=2))
