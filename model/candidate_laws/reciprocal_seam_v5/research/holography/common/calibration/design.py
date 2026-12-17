"""Interval certification of a full return on an explicitly prepared reference."""

import json
from hashlib import sha256
from itertools import combinations, pairwise
from math import floor
from pathlib import Path

from flint import acb, acb_mat, arb, arb_mat, ctx

from ..echo import solve

HERE = Path(__file__).resolve().parent
ECHO = HERE.parent / "echo"
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
HELD = "1c9fc94158ce794fb40b579891be6ebb0fcfc3b919a0dbc4ebf71a3d1f2f334d"
DURATIONS = (128, 256)
N = 15
IX = range(N)


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def open_data():
    assert __debug__
    assert (
        digest(HERE.parents[3] / "cloud/receipts/level202-r13952/manifest.json") == PIN
    )
    for k, v in json.loads((ECHO / "seal.json").read_bytes()).items():
        assert digest(ECHO / k) == v
    assert digest(ECHO / "held.json") == HELD
    train = json.loads((ECHO / "train.json").read_bytes())
    assert train["registration"]["sha256"] == PIN
    return train, json.loads((ECHO / "held.json").read_bytes())


def adj(x):
    return x.conjugate().transpose()


def diagonal(diag):
    return acb_mat([[diag[k] if i == k else 0 for k in IX] for i in IX])


def evolution(reg, index, sender, j, flux):
    """Ball arithmetic on the inferred electric costs, relative to the sender."""
    nodes = reg["sites"]
    slots, m = solve.calendar(reg, index)
    children, first, _ = solve.paths(reg, index, sender)
    price = {sender: 0}
    for x, edges in children.items():
        for _, y, k, sign in edges:
            price[y] = price[x] + j * (j + 2 * sign * flux[k])
    start = min(x for x in first.values() if x)
    ref = [arb(price[i]) / 108 for i in nodes]
    G = arb.pi() / 4
    U = diagonal([1] * N)
    for n in range(start, start + m):
        gate = diagonal([acb(0, -p).exp() for p in ref])
        for k, t in slots.items():
            if t != n % m + 1:
                continue
            _, a, b = reg["order"][k]
            i, s = nodes.index(a), nodes.index(b)
            d = (ref[s] - ref[i]) / 2
            z = (G * G + d * d).sqrt()
            u = acb(0, -(ref[i] + ref[s]) / 2 - G).exp()
            v = acb(0, z.sin() / z)
            gate[i, i] = u * (z.cos() + v * d)
            gate[s, s] = u * (z.cos() - v * d)
            gate[i, s] = gate[s, i] = u * v * G
        U = gate * U
    assert (adj(U) * U).contains(diagonal([1] * N))
    return U, start, m, gate


def weights(U, gate):
    vals, V = U.eig(right=True, algorithm="rump")
    order = sorted(IX, key=lambda i: float(vals[i].arg()))
    den = [sum(abs(V[i, k]) ** 2 for i in IX).sqrt() for k in IX]
    B = acb_mat([[V[i, k] / den[k] for k in order] for i in IX])
    phases = [vals[i].arg() for i in order]
    assert all(abs(a) < arb.pi() for a in phases)
    assert all(a < b for a, b in combinations(phases, 2))
    assert (adj(B) * B).contains(diagonal([1] * N))
    assert all(abs(U[i, i]) > 0 for i in IX)
    W = U**5
    T = adj(B) * W
    Y = acb_mat([[B[gate, k].conjugate() * W[gate, i] for i in IX] for k in IX])
    A = arb_mat(
        [
            [abs(B[i, k]) ** 2 for i in IX]
            + [abs(T[k, i] - Y[k, i]) ** 2 + abs(Y[k, i]) ** 2 for i in IX]
            for k in IX
        ]
    )
    assert all(x > 0 for x in A.entries())
    marked = arb_mat([[A[i, k + N] for k in IX] for i in IX])
    assert abs(marked.det()) > 0
    J = A.transpose() * (A * A.transpose()).inv()
    bound = max(sum(abs(x) for x in row) for row in J.tolist())
    assert bound < 97 and 97 * ((arb.pi() / 640).exp() - 1) < arb(1) / 2
    return phases, B, A, J, bound


def waits(angles):
    """For each folded gap, a three-point convex mixture annihilates it."""
    seq = []
    for a, b in combinations(angles, 2):
        g = arb.pi() - abs(arb.pi() - (b - a))
        m = floor(float(arb.pi() / g))
        assert 0 < m and m * g < arb.pi() < (m + 1) * g
        p = [g.sin(), -((m + 1) * g).sin(), (m * g).sin()]
        assert min(p) > 0
        seq.append([m, *[float(x / sum(p)) for x in p]])
    return seq


def decode_dates(phases, V, launch, cut, local, shots):
    # This sender is a leaf. Its first gate is the last factor of a return
    # from that same cut. All preceding gates fix the opening word.
    W = adj(V) * launch
    parts = [V[cut, k] * W[k, cut] for k in IX]
    signal = []
    for n in range(1024):
        p = abs(sum(parts[k] * acb(0, n * phases[k]).exp() for k in IX)) ** 2
        assert p.rad() < arb("1e-24")
        signal.append(p)
    decoded = []
    worst = 1
    for n in sorted(local):
        lo, hi = solve.window(n, shots)
        match = [k for k, p in enumerate(signal) if not (p < lo or p > hi)]
        assert len(match) == 1 and lo < signal[match[0]] < hi
        decoded.append(match[0])
        margin = min(max(p - hi, lo - p) for k, p in enumerate(signal) if k != match[0])
        assert margin > 0
        worst = min(worst, float(margin))
    return decoded, float(f"{worst:.8g}")


def calibration(reg, run, h, flux, counts):
    sender, charge = run
    cut = reg["sites"].index(sender)
    U, start, period, launch = evolution(reg, h, sender, charge, flux)
    phases, V, _A, J, bound = weights(U, reg["sites"].index(1119))
    local = [c[cut] for c in counts]
    dates, margin = decode_dates(phases, V, launch, cut, local, reg["shots"])
    assert dates == [local.index(i) + 9 for i in sorted(local)]
    hit = [max(range(5), key=lambda n: counts[n][i]) for i in IX]
    floor_hit = min(
        solve.window(counts[n][i], reg["shots"])[0] for i, n in enumerate(hit)
    )
    assert floor_hit > 0.0007
    seq = waits(phases)
    record = {
        "sender": sender,
        "decoded_in_count_order": dates,
        "margin": margin,
        "contrast": charge,
        "layer": start,
        "period": period,
        "local_hit_waits": [n + 9 for n in hit],
        "hit_lower": round(floor_hit, 9) - 1e-9,
        "phases": [round(float(a), 13) for a in phases],
        "max_wait": sum(r[0] + 1 for r in seq),
        "inverse_bound": round(float(bound), 8) + 1e-8,
        "preparations": [],
    }
    for duration in DURATIONS:
        raw = [(-a / duration).exp() for a in phases]
        r = [x / sum(raw) for x in raw]
        p = (J * arb_mat([[x] for x in r])).entries()
        assert all(x > arb(1) / 100 for x in p)
        assert sum(p).contains(1)
        rho = V * diagonal(r) * adj(V)
        reads = []
        for z in (acb(0, 1), acb(0, -1), 1):
            M = U * diagonal([z if i == cut else 1 for i in IX])
            mu = (M * rho * adj(M))[cut, cut]
            assert mu.imag.contains(0) and mu.real.rad() < arb("1e-25")
            reads.append(round(float(mu.real), 13))
        record["preparations"].append(
            {
                "duration": duration,
                "weights": [round(float(x), 15) for x in p],
                "plus": reads[0],
                "minus": reads[1],
                "bare": reads[2],
            }
        )
    return record, phases, seq


def intervals(phases):
    gap = sorted([b - a for a, b in combinations(phases, 2)], key=float)
    folded = sorted([arb.pi() - abs(arb.pi() - g) for g in gap], key=float)
    assert all(a < b for a, b in combinations(gap, 2))
    return folded, sorted([a / b for a, b in combinations(gap, 2)], key=float)


def distance(x, y):
    # The nearest opposite-labelled neighbours attain the closest cross difference.
    z = sorted(
        [(a, i) for i, s in enumerate((x, y)) for a in s], key=lambda p: float(p[0])
    )
    assert all(a < b for (a, _), (b, _) in pairwise(z))
    return min(b - a for (a, i), (b, j) in pairwise(z) if i != j)


def design():
    train, held = open_data()
    reg = train["registration"]
    result = {"manifest": PIN, "echo_counts": HELD, "cases": []}
    wait = []
    with ctx.workprec(176):
        for name, bank in train["cohorts"].items():
            fields = solve.solve(reg, bank)["recovered"]
            for h, panel in enumerate(held[name]):
                case = {"field": name, "tree": h, "runs": []}
                tables = []
                for run, row in zip(reg["runs"], panel, strict=True):
                    item, phases, seq = calibration(reg, run, h, fields, row["later"])
                    wait.append(seq)
                    case["runs"].append(item)
                    tables.append(intervals(phases))
                for trial, source in zip(case["runs"][:-1], tables[:-1], strict=True):
                    nearest = [
                        distance(x, y) for x, y in zip(source, tables[-1], strict=True)
                    ]
                    assert nearest[0] > arb("1e-7") and nearest[1] > arb("1e-10")
                    trial["gap_to_colour"] = [float(f"{float(x):.8g}") for x in nearest]
                result["cases"].append(case)
    return result, wait


if __name__ == "__main__":
    data, seq = design()
    for name, row in [("prediction", data), ("wait", seq)]:
        (HERE / f"{name}.json").write_text(
            json.dumps(row, separators=(",", ":")) + "\n"
        )
