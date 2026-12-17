"""Recover the two central face differences from a sparse set of histories.

Work modulo a prime to check operator coefficients without floating errors.
The proof in the paper uses real linear identities with rational coefficients.
"""

import json
from collections import deque

from .sphere_history import Sphere

MOD = 65537


def wave(mesh, a, b, steps):
    for _ in range(steps):
        yield a
        a, b = (
            b,
            [
                (
                    2 * b[i]
                    - a[i]
                    + (sum(b[j] for j in adj) - len(adj) * b[i])
                    * 2
                    * pow(3 * len(adj), -1, MOD)
                )
                % MOD
                for i, adj in enumerate(mesh.adj)
            ],
        )


def differences(x, edges):
    return {(i, j): (x[j] - x[i]) % MOD for i, j in edges}


def recover(mesh, records):
    n = mesh.n
    margin = max(0, n - 3)
    if len(records) != 2 * margin + 2:
        raise ValueError("Provide both central counts and propagation margins")
    samples = mesh.sides | mesh.strips
    adjacent = [[] for _ in mesh.adj]
    for i, j in samples:
        adjacent[i].append(j)
        adjacent[j].append(i)
    x = []
    for data in records:
        if set(data) != samples:
            raise ValueError("Missing or extra reading")
        values = {mesh.tip: 0}
        queue = deque([mesh.tip])
        while queue:
            i = queue.popleft()
            for j in adjacent[i]:
                v = (values[i] + (data[i, j] if i < j else -data[j, i])) % MOD
                if j not in values:
                    values[j] = v
                    queue.append(j)
                elif values[j] != v:
                    raise ValueError("Inconsistent oriented cycle")
        x.append(values)

    for j in range(1, n - 2):
        for t in range(j, len(x) - j):
            v = x[t]
            # The reference vertex has degree five and mass 5/6.
            correction = sum(v[q] for q in mesh.adj[mesh.tip]) * 6 * pow(5, -1, MOD)
            for tri in mesh.blocks:
                for i in range(1, n - j - 1):
                    p = tri[i, j]
                    a = x[t - 1][p] - 2 * v[p] + x[t + 1][p]
                    omitted = tri[i, j + 1]
                    known = sum(v[q] for q in mesh.adj[p] if q != omitted)
                    v[omitted] = (9 * a + correction + 6 * v[p] - known) % MOD
    return [differences(v, mesh.edges) for v in x[margin : margin + 2]]


def hidden(mesh):
    """An alternating interior signal, with opposite reflections across sides."""
    x = [0] * len(mesh.ids)
    for pos, block in enumerate(mesh.blocks):
        # Order the corners coherently on the oriented surface.
        sign = (1, -1, 1, -1)[pos % 4]
        for (i, j), idx in block.items():
            k = mesh.n - i - j
            x[idx] = sign * i * j * k * (i - j) * (j - k) * (k - i) % MOD
    return x


def trial(level):
    mesh = Sphere(2**level)
    count = 2 * max(0, mesh.n - 3) + 2
    measured = mesh.sides | mesh.strips
    zeros = [0] * len(mesh.ids)
    start = [(29 * i**3 + 13 * i + 17) % MOD for i in range(len(zeros))]
    next_values = [(11 * i**2 + 123) % MOD for i in range(len(zeros))]
    trajectories = list(wave(mesh, start, next_values, count))
    rec = [differences(x, measured) for x in trajectories]
    inferred = recover(mesh, rec)
    center = count // 2 - 1
    if inferred != [
        differences(x, mesh.edges) for x in trajectories[center : center + 2]
    ]:
        raise ArithmeticError("Central readings not recovered")
    states = list(wave(mesh, hidden(mesh), zeros, count + 2))
    if any(x[q] for x in states for q in mesh.skeleton):
        raise ArithmeticError("Boundary control is visible")
    return {
        "level": level,
        "seams": len(mesh.edges),
        "read": len(measured),
        "counts": count,
        "central_comparisons": 2 * len(mesh.edges),
        "mismatches": 0,
        "hidden_at_start": sum(x != 0 for x in states[0]),
        "hidden_detected_by_strips": sum(
            v != 0 for v in differences(states[0], mesh.strips).values()
        ),
    }


if __name__ == "__main__":
    print(json.dumps([trial(level) for level in range(1, 6)], indent=2))
