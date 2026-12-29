"""Find disjoint proper-turn orbits in the complete Level 3 trivalent screen."""

from collections import deque
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[4]
sys.path.insert(0, str(LAW))
from screen import FACES, Screen  # noqa: E402
from opening import prepare  # noqa: E402

PRIOR = runpy.run_path(str(HERE.parent / "read.py"))
old = PRIOR["load"](PRIOR["OLD"] / "books.json.gz")["design"]


def rotate_home(h, r, level):
    face, index = divmod(h, 4**level)
    im = [r[v] for v in FACES[face]]
    target = next(j for j, f in enumerate(FACES) if set(f) == set(im))
    shift = FACES[target].index(im[0])
    assert all(im[k] == FACES[target][(k + shift) % 3] for k in range(3))
    for power in reversed(range(level)):
        kid = index // 4**power % 4
        if kid < 3:
            index += ((kid + shift) % 3 - kid) * 4**power
            break
    return target * 4**level + index


def design():
    level, r = old["level"], old["turn"]
    screen = Screen(level)
    bank = prepare(level, stock=1)
    rot = [rotate_home(h, r, level) for h in range(screen.n_homes)]
    sectors = [u // 2 for u in old["gates"]]
    orbit = {}
    for h in range(screen.n_homes):
        turn = [h]
        for _ in range(4):
            turn.append(rot[turn[-1]])
        assert rot[turn[-1]] == h
        assert {rot[int(n)] for n in screen.across[h]} == set(screen.across[rot[h]])
        orbit[h] = turn
    usable = {h for h, full in orbit.items() if all(bank.active[2 * j] for j in full)}

    def solve(start, excluded):
        dest = rot[start]
        allowed = usable - excluded - (set(orbit[start]) - {start, dest})
        adjacency = {
            h: sorted(set(map(int, screen.across[h])) & allowed) for h in allowed
        }
        initial = dest, 1
        distance = {initial: 0}
        queue = deque([initial])
        while queue:
            h, parity = queue.popleft()
            for n in adjacency[h]:
                next_state = n, 1 - parity
                if next_state not in distance:
                    distance[next_state] = distance[h, parity] + 1
                    queue.append(next_state)

        def search(node, limit, visited):
            h, parity = node
            if node == initial:
                return [h]
            if distance[node] > limit:
                return []
            for n in adjacency[h]:
                nxt = n, 1 - parity
                orbit_id = min(orbit[n])
                if nxt != initial and orbit_id in visited:
                    continue
                tail = search(nxt, limit - 1, visited | {orbit_id})
                if tail:
                    return [h] + tail
            return []

        for limit in range(distance[start, 0], distance[start, 0] + 11, 2):
            route = search((start, 0), limit, {min(orbit[start])})
            if route:
                return route
        return []

    used = set()
    cycles = []
    for v in (0, 11, 1, 5):
        # On a fixed pole, r permutes the five triangle flags for the same
        # sector. Moving poles retain the flags in the original aperture.
        h = sectors[v]
        excluded = used | {u for j, u in enumerate(sectors) if j != v and u != rot[h]}
        route = solve(h, excluded)
        assert route, (v, h)
        ring = [orbit[base][k] for k in range(5) for base in route[:-1]]
        assert len(set(ring)) == len(ring) and used.isdisjoint(ring)
        assert all(
            n in screen.across[base]
            for base, n in zip(ring, ring[1:] + ring[:1], strict=True)
        )
        assert len(route) % 2 == 0 and ring[0] == h
        used.update(ring)
        cycles.append([v, route, ring])
    return bank, r, sectors, cycles


if __name__ == "__main__":
    _, _, _, cycles = design()
    for v, segment, ring in cycles:
        print(v, segment, len(ring))
