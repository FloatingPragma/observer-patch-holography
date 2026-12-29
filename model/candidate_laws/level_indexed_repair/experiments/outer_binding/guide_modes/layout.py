"""Find the same 31-station contact pattern on each physical mounting."""

from collections import deque


def guide(mesh):
    rows = mesh.near.tolist()
    good = {
        u // 2
        for u in range(0, mesh.sink, 2)
        if mesh.active[u]
        and mesh.sink not in rows[u]
        and all(mesh.sink not in rows[v] for v in rows[u])
    }
    for origin in sorted(good):
        todo = deque([[origin]])
        seen = {origin}
        while todo:
            homes = todo.popleft()
            if len(homes) == 31:
                path = [2 * u + i % 2 for i, u in enumerate(homes)]
                side = [[v for v in rows[u] if v not in path] for u in path]
                if [len(row) for row in side] != [2] + [1] * 29 + [2]:
                    continue
                if len({v for row in side for v in row}) != 33:
                    continue
                for r in (3, 4, 6):
                    a, b = [side[15 + j][0] for j in (-r, r)]
                    if b in rows[a] or any(
                        len(set(rows[u]) & set(path)) != 1 for u in (a, b)
                    ):
                        break
                else:
                    return path, side
                continue
            for v in rows[2 * homes[-1]]:
                nxt = v // 2
                if nxt in good and nxt not in seen:
                    seen.add(nxt)
                    todo.append(homes + [nxt])
    raise ValueError("No enrolled physical guide with two independent returners")
