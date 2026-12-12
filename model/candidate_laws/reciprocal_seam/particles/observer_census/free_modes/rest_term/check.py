"""Independent archive-free check of the full 27-face replay inference."""

from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def need(x):
    if not x:
        raise ValueError("Inconsistent record")


def modular_rank(rows):
    p = 1000000007
    basis = {}
    for row in rows:
        a = [x % p for x in row]
        for j, b in sorted(basis.items()):
            a = [(x - a[j] * v) % p for x, v in zip(a, b, strict=True)]
        idx = next((i for i, v in enumerate(a) if v), None)
        if idx is not None:
            inv = pow(a[idx], -1, p)
            basis[idx] = [(x * inv) % p for x in a]
    return len(basis)


def inspect():
    info = json.loads((HERE / "readings.json").read_text())["panel"]
    data = json.loads((HERE / "circulations.json").read_text())
    faces = info["circuit_offsets"]
    walks = [set(zip(f, f[1:] + f[:1])) for f in faces]
    near = [
        [j for j, other in enumerate(walks) for u, v in face if (v, u) in other]
        for face in walks
    ]
    need(len(faces) == 27 and all(len(f) == 6 for f in walks))
    need(not any(f & g for i, f in enumerate(walks) for g in walks[:i]))
    need(not near[2] and len({len(g) for g in near}) > 1)
    for name, d in [("reference", 25), ("joint", 27)]:
        rows = [[int(y) for y in row] for row in data[name]]
        need(len(rows) == 61 and all(len(row) == 27 for row in rows))
        need(
            sha256(json.dumps(rows).encode()).hexdigest() == info["turns_sha256"][name]
        )
        need(modular_rank(rows[1:28]) == d == info[name + "_rank"])
        if name == "reference":
            need(all(row[2] == row[3] - row[5] - row[8] + row[13] == 0 for row in rows))
        # Check each circuit by direct reversal of its sides. Independent
        # of the face matrix multiplication and the rational inverse.
        for n in range(1, len(rows) - 1):
            for i, adj in enumerate(near):
                x = rows[n][i]
                spread = 6 * x - sum(rows[n][j] for j in adj)
                need(18 * x - 81 * rows[n - 1][i] - rows[n + 1][i] == spread)
        print(
            name,
            d,
            "independent histories,",
            27 * (len(rows) - 2),
            "curvatures checked",
        )


if __name__ == "__main__":
    inspect()
