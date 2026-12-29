"""Recover every paid path and test the boundary prediction from local books alone."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MOUNTS = {"near": (), "far": tuple(range(6)), "one": (0,)}


def path_from_books(shot, src, hands, active, sites, incoming, outgoing):
    words = {int(k): iter(bytes.fromhex(v)) for k, v in shot.items()}
    path = [src]
    u = src
    while u in active:
        k = next(words[u])
        assert k == hands[u]
        hands[u] = (k + 1) % 3
        v = outgoing[u][k]
        receipt = next(words[v])
        assert 3 <= receipt < 6 and incoming[v][receipt - 3] == sites[u]
        path.append(v)
        u = v
    assert all(next(it, None) is None for it in words.values())
    return tuple(path)


def read_archive(filename):
    archive = json.loads(gzip.decompress((HERE / filename).read_bytes()))
    return read_records(archive, MOUNTS)


def read_records(archive, mounts):
    sites = archive["sites"]
    assert len(set(sites)) == len(sites) == 24
    incoming = [archive["chart"][str(u)][1] for u in sites]
    outgoing = [
        [sites.index(v) if v in sites else None for v in archive["chart"][str(u)][0]]
        for u in sites
    ]
    for i in range(6):
        assert set(outgoing[i]) == {(i + 1) % 6, (i - 1) % 6, 6 + i}
        assert set(outgoing[6 + i]) == {i, 12 + 2 * i, 13 + 2 * i}

    paths, response, periods = {}, {}, {}
    assert set(archive["groups"]) == {f"{m}/{s}" for m in mounts for s in range(6)}
    for mount, promoted in mounts.items():
        active = sorted([*range(6), *(6 + i for i in promoted)])
        G = [[None] * 6 for _ in range(6)]
        periods[mount] = []
        for src in range(6):
            key = f"{mount}/{src}"
            hands = archive["initial"].copy()
            opens, flows, exits = set(), Counter(), Counter()
            paths[key] = []
            shots = archive["groups"][key]
            for shot in shots:
                opening = tuple(hands[u] for u in active)
                assert opening not in opens
                opens.add(opening)
                path = path_from_books(
                    shot, src, hands, active, sites, incoming, outgoing
                )
                paths[key].append(path)
                flows.update(zip(path, path[1:]))
                exits[path[-1]] += 1
            assert all(hands[u] == archive["initial"][u] for u in active)
            assert sum(exits.values()) == len(shots) == len(opens)
            periods[mount].append(len(shots))
            for u in active:
                assert len({flows[u, v] for v in outgoing[u]}) == 1
            for i in range(6):
                rim = 6 + i
                sent = flows[i, rim]
                G[i][src] = F(sent, len(shots))
                if i in promoted:
                    assert sent == 3 * flows[rim, i] == 3 * exits[12 + 2 * i]
                    assert exits[12 + 2 * i] == exits[13 + 2 * i]
                else:
                    assert sent == exits[rim]
        response[mount] = G
    return paths, response, periods


def check_inverse(matrix, promoted):
    # Ring Laplacian plus the loss measured on each exterior branch.
    for i in range(6):
        loss = F(2, 3) if i in promoted else F(1)
        for j in range(6):
            rhs = (
                (2 + loss) * matrix[i][j]
                - matrix[(i - 1) % 6][j]
                - matrix[(i + 1) % 6][j]
            )
            assert rhs == int(i == j)


def main():
    paths, G, periods = read_archive("books.json.gz")
    assert (paths, G, periods) == read_archive("small.json.gz")
    for mount, promoted in MOUNTS.items():
        check_inverse(G[mount], promoted)
    near, one = G["near"], G["one"]
    for i in range(6):
        for j in range(6):
            assert one[i][j] == near[i][j] + near[i][0] * near[0][j] / (3 - near[0][0])
    assert near[3][3] == F(9, 20) and one[3][3] == F(23, 51)
    assert near[0][3] == F(1, 20) and one[0][3] == F(1, 17)
    print("Per-source periods:", periods)
    print("Source at ring 0:", {m: [str(row[0]) for row in G[m]] for m in G})
    for mount in MOUNTS:
        returned = repeated = total = 0
        for src in range(6):
            other = (src + 1) % 6
            sample = paths[f"{mount}/{src}"]
            total += len(sample)
            returned += sum(p[:3] == (src, other, src) for p in sample)
            repeated += sum(p[:4] == (src, other, src, other) for p in sample)
        assert returned > 0 and repeated == 0
        print(
            mount,
            "launches, forward-and-back prefixes, repeated directed door:",
            total,
            returned,
            repeated,
        )
    print("Every ordered path matches the complete Level 1 mounting.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
