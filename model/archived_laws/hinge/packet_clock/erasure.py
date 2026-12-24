"""Spatial recovery of missing Hinge launches, without their first words."""

from collections import Counter, deque
from hashlib import sha256
from itertools import combinations, product
import json

import numpy as np

from .. import law
from ..run import targets
from ..screen import Screen
from .field import align, unfold
from .propagation import toggle

CENTRE = 16383
ROOT = 40911
HIDDEN = (16383, 16380, 16381, 16382)
DIRECTIONS = {(1, 0): 1, (0, 1): 1, (1, -1): -1, (-1, 0): 1, (0, -1): 1, (-1, 1): -1}


def stencil():
    terms = {(0, 0): 1}
    for _ in range(9):
        nxt = Counter()
        for (x, y), a in terms.items():
            for (u, v), b in DIRECTIONS.items():
                nxt[x + u, y + v] += a * b
        terms = nxt
    return {p: w % 27 for p, w in terms.items() if w % 27}


def exterior(s, patch, missing):
    # align expects a connected traversal, so go around the missing region.
    first = next(h for h in patch if h not in missing)
    seen = {first: patch[first]}
    queue = deque([first])
    while queue:
        for i in s.across[queue.popleft()]:
            if i in patch and i not in seen and i not in missing:
                queue.append(i)
                seen[i] = patch[i]
    assert len(seen) == len(patch) - len(missing)
    return seen


def candidates(w, m):
    return [q for q in (3, 4, 5) if (w - q) % m == 0 or (w + q) % m == 0]


def fault_test(votes):
    expected = votes[0]
    assert len(votes) == 6 and votes.count(expected) == 6
    wrong = [q for q in (3, 4, 5) if q != expected]
    count = 0
    for errors in (0, 1, 2):
        for sites in combinations(range(6), errors):
            for values in product(wrong, repeat=errors):
                x = votes.copy()
                for i, q in zip(sites, values, strict=True):
                    x[i] = q
                assert Counter(x).most_common(1)[0][0] == expected
                count += 1
    return count


class Stations:
    def __init__(self, s, missing=HIDDEN):
        self.s = s
        self.missing = missing
        near = unfold(s, CENTRE, 3)
        patch = unfold(s, CENTRE, 72 + max(near[h][-1] for h in missing))
        self.outside = exterior(s, patch, missing)
        coords = {row[:3]: int(h) for h, row in patch.items()}
        self.routes = {}
        self.receivers = set()
        terms = stencil()
        for h in missing:
            x, y, c = patch[h][:3]
            self.routes[h] = []
            for u, v in DIRECTIONS:
                a, b = x + 18 * u, y + 18 * v
                station = coords[a, b, c]
                self.receivers.add(station)
                sources = {
                    coords[a + 2 * i, b + 2 * j, c]: w for (i, j), w in terms.items()
                }
                assert sources.pop(h) in (1, 26)
                assert all(p in self.outside for p in sources)
                self.routes[h].append((station, sources))
        self.eligible = np.zeros((s.n_homes, 3), dtype=bool)
        self.eligible[list(self.outside)] = True
        self.eligible &= np.isin(s.across, list(self.outside))

    def recover(self, first, late):
        # first contains no words in either direction across the cut.
        assert not first[~self.eligible].any()
        assert set(late) == self.receivers
        frames, conflicts = align(self.s, self.outside, -np.sign(first))
        if conflicts:
            return dict(frame_conflicts=conflicts)
        answers = {}
        for h, routes in self.routes.items():
            votes = []
            coarse = []
            for station, sources in routes:
                received = late[station]
                assert received % 3 == 0
                total = frames[station] * (received // 3) * pow(2**35, -1, 27)
                for p, weight in sources.items():
                    outgoing = first[self.s.across[p], self.s.back[p]]
                    outgoing = outgoing[outgoing != 0]
                    assert (
                        len(outgoing)
                        and np.all(abs(outgoing) == abs(outgoing[0]))
                        and abs(outgoing[0]) % 3 == 0
                    )
                    total -= weight * frames[p] * (abs(outgoing[0]) // 3)
                (q,) = candidates(total, 27)
                votes.append(q)
                coarse.append(candidates(total, 9))
            assert all(x == coarse[0] for x in coarse)
            answers[str(h)] = dict(votes=votes, mod9=coarse[0], cases=fault_test(votes))
        return answers


def run(
    net, opening, root, rule="hinge", steps=36, compare=False, panel=False, extra=()
):
    """Stream full arrivals. No stencil or inferred value enters the run."""
    s = net.s
    goal = targets(s, rule)
    signs, _, counts = law.settle_one_by_one(s, opening, goal, root)
    wire = law.wiring(s, signs)
    words = law.start(s, counts).ravel().tolist()
    check, _, q = law.settle(s, opening, goal, root)
    state = law.start(s, q.astype(object))
    digest = sha256()
    hidden = []
    windows = {i: [] for i in net.receivers.union(extra)} if panel else {}
    for i in range(steps):
        words = law.step_one_by_one(*wire, words)
        digest.update((json.dumps(words, separators=(",", ":")) + "\n").encode())
        state = law.step(s, check, state)
        row = np.array(words, dtype=object).reshape(-1, 3)
        assert np.array_equal(state, row)
        if i == 0:
            first = row
        for j, history in windows.items():
            history.append(tuple(row[j]))
        if compare:
            residues = (row % 27).astype(np.int8)
            residues[list(net.missing)] = 0
            hidden.append(residues)
    if steps == 1:
        return -np.sign(first).astype(np.int8), digest.hexdigest()
    assert steps == 36
    early = np.where(net.eligible, first, 0)
    late = {i: int(sum(row[i]) % 81) for i in net.receivers}
    answers = net.recover(early, late)
    # Reveal the original at its neighbours only after decoding all the votes.
    truth = {}
    for h in net.missing:
        outgoing = abs(first[s.across[h], s.back[h]])
        assert np.all(outgoing == outgoing[0]) and outgoing[0] % 3 == 0
        truth[str(h)] = outgoing[0] // 3
    result = dict(sha256=digest.hexdigest(), answers=answers, truth=truth)
    if panel:
        # These checks can use the revealed first reports, never the reader.
        result["windows"] = windows
        result["signs_sha256"] = sha256(
            np.sign(first).astype(np.int8).tobytes()
        ).hexdigest()
        launch = abs(first[s.across[:, 0], s.back[:, 0]]) // 3
        assert np.all(
            launch[[i for i in range(len(launch)) if i not in net.missing]] == 3
        )
        strength, rem = divmod((row * row).sum(), 3 * 9**steps)
        assert not rem and strength == int(launch @ launch)
        result["strength"] = strength
    if compare or panel:
        result["early_sha256"] = sha256(early.astype(np.int8).tobytes()).hexdigest()
        result["residues"] = [late[i] for i in sorted(net.receivers)]
    return result, hidden


def switched(s, opening, a, b):
    return toggle(s, opening, a, int(np.flatnonzero(s.across[a] == b)[0]))


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    s = Screen(6)
    net = Stations(s)
    data = dict(
        stations={str(h): [i for i, _ in routes] for h, routes in net.routes.items()}
    )
    for seed, root, rule in (
        (14130190, 0, "hinge"),
        (14130191, 0, "hinge"),
        (14130191, ROOT, "hinge"),
        (14130191, 0, "flat"),
    ):
        data[f"{seed}-{root}-{rule}"], _ = run(net, law.opening(s, seed), root, rule)
    base, data["pilot"] = run(net, law.opening(s, 14130192), ROOT, steps=1)
    first = switched(s, switched(s, base, 16381, 16383), 16380, 16374)
    second = switched(s, first, 16383, 16380)
    for h in (16383, 16380):
        second = toggle(s, second, h, np.arange(3))
    data["four"], x = run(net, first, ROOT, compare=True)
    data["five"], y = run(net, second, ROOT, compare=True)
    data["differences_mod27"] = sum(
        int(np.count_nonzero(a != b)) for a, b in zip(x, y, strict=True)
    )
    return data


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
