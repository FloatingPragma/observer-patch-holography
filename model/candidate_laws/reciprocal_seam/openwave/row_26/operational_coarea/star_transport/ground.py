"""Ground comparison on the ten-owner vacancy support and its continuation."""

import argparse
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.sparse import diags

from .carrier import require
from .response import release, infinite, stable, matches

HERE = Path(__file__).resolve().parent


def parity_maps(tags):
    """The three commuting exchanges of whole sibling locations."""
    lookup = {tuple(t): k for k, t in enumerate(tags)}
    for i in (4, 6, 8):
        alt = tags.copy()
        alt[:, [i, i + 1]] = alt[:, [i + 1, i]]
        index = np.array([lookup[tuple(t)] for t in alt])
        signs = 1 - 2 * ((tags[:, i] == 1) & (tags[:, i + 1] == 1))
        yield index, signs


def parity_block(size, maps, odd):
    """Integer orbit columns. A stabilizer of opposite character kills a column."""
    unused = set(range(size))
    columns = []
    while unused:
        k = min(unused)
        signed = {(k, 1)}
        for (index, sign), flip in zip(maps, odd, strict=True):
            signed |= {
                (int(index[i]), int(sign[i] * s * (-1) ** flip)) for i, s in signed
            }
        unused.difference_update(i for i, _ in signed)
        if len(dict(signed)) != len(signed):
            continue
        col = np.zeros(size, dtype=np.int64)
        for i, s in signed:
            col[i] = s
        columns.append(col)
    return np.column_stack(columns)


def negative_count(block):
    """Sparse rational symmetric elimination, using only congruences."""
    entries = [{j: Q(int(row[j])) for j in np.flatnonzero(row)} for row in block]
    active = set(range(len(entries)))
    negative = 0
    while active:
        i = min(
            (j for j in active if entries[j].get(j)), key=lambda j: (len(entries[j]), j)
        )
        pivot = entries[i].pop(i)
        negative += int(pivot < 0)
        adj = list(entries[i].items())
        for u, (j, y) in enumerate(adj):
            del entries[j][i]
            for k, z in adj[u:]:
                value = entries[j].get(k, 0) - y * z / pivot
                if value:
                    entries[j][k] = entries[k][j] = value
                else:
                    entries[j].pop(k, None)
                    entries[k].pop(j, None)
        active.remove(i)
    return negative


def ticket():
    tags, flux, twice, _ = release.swaps(0)
    h18 = 9 * twice + diags(np.sum(flux**2, axis=1), dtype=np.int64)
    maps = list(parity_maps(tags))
    h = h18.toarray()
    for i, s in maps:
        require(
            np.array_equal(h, h[np.ix_(i, i)] * s[:, None] * s[None, :]),
            "Broken arm symmetry",
        )
    sectors = {}
    for mask in product(range(2), repeat=3):
        P = parity_block(len(tags), maps, mask)
        gram = P.T @ P
        K = P.T @ (h18 @ P)
        counts = [negative_count(1000 * K - 18 * g * gram) for g in (17860, 17861)]
        require(counts == [0, int(sum(mask) == 1)], "Changed ground degeneracy")
        sectors["".join(map(str, mask))] = dict(dim=P.shape[1], below=counts)
    require(sum(x["dim"] for x in sectors.values()) == 840, "Lost parity sector")
    return tags, h / 18, sectors


def probe(tags, h, ground, row, sign):
    pos = np.column_stack([row["inward"], row["transverse"]])
    phi = np.zeros(10)
    for (a, b), f in zip(release.EDGES, row["flux"], strict=True):
        phi[b] = phi[a] - sign * f / 9
    q = np.asarray(release.CHARGE_THIRDS)[tags]
    X = np.column_stack(((tags != 0) @ pos / 4, q @ pos))
    w = q @ phi
    levels, U = np.linalg.eigh(ground.T @ (w[:, None] * ground))
    require(levels[1] - levels[0] > 1e-10, "Unresolved projected ground")
    # The source sorts the three prepared levels. The initial density is a choice.
    i, j = np.nonzero(h)
    dx = X[i] - X[j]
    dw = w[i] - w[j]

    def read(basis):
        weight = -h[i, j] * np.sum(basis[i] * basis[j], axis=1) / basis.shape[1]
        K = dx.T @ (weight[:, None] * dx)
        require(np.linalg.eigvalsh(K)[0] > 1e-8, "Nonpositive phase curvature")
        A = K[:2, 2:] @ np.linalg.inv(K[2:, 2:])
        B = np.hstack((np.eye(2), -A))
        require(np.linalg.norm(B @ K[:, 2:]) < 1e-12, "Bad electrical subtraction")
        raw = -dx.T @ (weight * dw)
        return float((B @ raw)[0])

    return dict(
        gap=levels[1] - levels[0], selected=read(ground @ U[:, :1]), unread=read(ground)
    )


def survey():
    tags, h, sectors = ticket()
    energy, modes = np.linalg.eigh(h)
    ground = modes[:, :3]
    require(
        energy[2] - energy[0] < 1e-10 and energy[3] - energy[2] > 1e-4, "Degeneracy"
    )
    D = np.asarray(release.CHARGE_THIRDS)[tags] @ release.POSITIONS[:, 0]
    moment = np.linalg.eigvalsh(ground.T @ (D[:, None] * ground))
    n = np.sum(tags[:, 4:] != 0, axis=1)
    rim = ground.T @ (n[:, None] * ground)
    require(np.max(abs(rim - rim[0, 0] * np.eye(3))) < 1e-10, "Unequal rim occupation")
    regular = []
    for row in infinite():
        records = [probe(tags, h, ground, row, sign) for sign in (1, -1)]
        require(abs(sum(x["unread"] for x in records)) < 1e-12, "Unread signal")
        regular.append(dict(radius=row["radius"], records=records))
    return dict(
        sectors=sectors,
        energy=energy[0],
        next_level=energy[3],
        dipoles=moment.tolist(),
        tip_occupancy=rim[0, 0],
        lifted_mean_energy=energy[0] + 17 * rim[0, 0],
        regular=regular,
    )


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    encoded = json.dumps(stable(survey()), indent=2, sort_keys=True, default=str) + "\n"
    path = HERE / "ground.json"
    if args.record:
        with path.open("x", encoding="utf-8") as f:
            f.write(encoded)
    elif not matches(json.loads(encoded), json.loads(path.read_bytes())):
        raise SystemExit("Different ground-state comparison")
    print("Verified all eight vacancy parity sectors and projected responses.")


if __name__ == "__main__":
    main()
