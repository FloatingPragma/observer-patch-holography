"""Carried returns before reset, traced by local slots in delivered journals."""
from collections import Counter
import json

import numpy as np

from ..chime import memory, ports, sphere
from ..unison import versions
from ..unison.round_screen import law as arc
from ..unison_dwell.read import receive
from . import law


def closed(route):
    """All nonempty closed intervals, including a prefix or suffix."""
    return [(i, j) for j, v in enumerate(route) for i in range(j) if route[i] == v]


def opportunities(peers):
    """Simple directed circuits ordered by appointments. Ignore loads and coins."""
    def visit(path):
        site = path[-1]
        first = 0 if len(path) == 1 else peers[site].index(path[-2]) + 1
        for dest in peers[site][first:]:
            if dest == path[0]:
                yield path + [dest]
            elif dest not in path:
                yield from visit(path + [dest])
    for origin in range(len(peers)):
        yield from visit([origin])


def walk(peers, swaps, origin):
    """Run one token forward through each local list. Retain nonmoving turns."""
    route, turns = [origin], []
    site, slot = origin, 0
    while slot < len(peers[site]):
        dest = peers[site][slot]
        move = bool(swaps[site, slot])
        turns.append((site, dest, move))
        if move:
            site, slot = dest, peers[dest].index(site)
            route.append(site)
        slot += 1
    return route, turns


def product(angles):
    """Chronological product by spectral decomposition of the supplied ports."""
    u = np.eye(5, dtype=complex)
    for port, z in angles:
        d, basis = np.linalg.eigh(ports.H[port])
        u = ((basis * np.exp(1j * d * z)) @ basis.conj().T) @ u
    return u


def comparison(log, tape, signs, t, route, turns, i, j):
    """Score the sign at the end of the entire path, retaining every turn."""
    peers, faces = log["partners"], log["faces"]
    x, y = route[0], route[-1]
    slots = {tuple(pair): k for k, pair in enumerate(memory.chart(log)[0])}
    colours = law.colours(log["level"])

    def angle(time, a, b):
        e, f = sorted(set(faces[a]).intersection(faces[b]))
        port = int(law.FACE[(colours[e] ^ colours[f]) - 1])
        k = slots[e, f]
        z = (tape["lo"][time, k] - tape["hi"][time, k]) * np.sqrt(arc.S) / 2
        return port, float(z if a < b else -z)

    def forecast(origin, current):
        past = np.flatnonzero(signs[:t, origin])
        start = int(past[-1]) + 1 if len(past) else 0
        word = [angle(s, origin, b) for s in range(start, t) for b in peers[origin]]
        word.extend(angle(t, a, b) for a, b, _ in current)
        age = t + 1 - start
        # The block phase commutes with the pulses.
        q = law.PLUS.copy()
        q[3:] *= np.exp(-1j * versions.THETA * age)
        def prob(seq):
            return float(abs(np.vdot(law.TEST[y % 2], product(seq) @ q))**2)
        return age, len(word), prob(word), prob(reversed(word))

    age, count, full, reverse = forecast(x, turns)
    stay = forecast(y, [(y, b, False) for b in peers[y]])[2]
    loop = route[i:j+1]
    crossing = [angle(t, a, b) for a, b in zip(loop, loop[1:])]
    u = product(crossing)
    return dict(
        write=t+1, route=route, closed_indices=[i, j], age=age,
        loop_ranks=[log["ballots"][a] for a in loop[:-1]],
        shared_corners=sorted(set.intersection(*(set(faces[a]) for a in loop))),
        crossing_port_z=crossing, turns_through_read=count,
        terminal_sign=int(signs[t, y]), p_plus=dict(full=full, reverse=reverse, stay=stay),
        crossing_only=dict(
            nine_minus_trace3_sq=float(9-abs(np.trace(u[:3, :3]))**2),
            four_minus_trace2_sq=float(4-abs(np.trace(u[3:, 3:]))**2),
            one_minus_real_det3_in_supplied_frame=float(1-np.linalg.det(u[:3, :3]).real)),
    )


def trial(folder):
    log, tape, signs, receipts = receive(folder)
    peers, ranks, T = log["partners"], log["ballots"], log["passes"]
    words = sphere._codes(log).reshape(len(peers), T, 3).transpose(1, 0, 2)
    a, b, after = words // 27, words // 9 % 3, words // 3 % 3
    swaps = (a != after) & ((a + b) % 2 == 1)
    eligible = list(opportunities(peers))
    paths, loops = Counter(), []
    for t in range(T):
        starts = np.flatnonzero(swaps[t].any(axis=1)).tolist()
        ends, used = [], set()
        for origin in starts:
            route, turns = walk(peers, swaps[t], origin)
            if not signs[t, route[-1]]:
                raise ValueError("moved hand escaped the end-of-write read")
            ends.append(route[-1])
            paths[len(route)-1] += 1
            for edge in zip(route, route[1:]):
                if edge in used:
                    raise ValueError("reused directed swap")
                used.add(edge)
            if any(ranks[u] <= ranks[v] for u, v in zip(route, route[2:])):
                raise ValueError("appointment order violation")
            for i, j in closed(route):
                if (j-i) % 2 == 0:
                    raise ValueError("even return contradicts strict two-step descent")
                loops.append(comparison(log, tape, signs, t, route, turns, i, j))
        if sorted(ends) != starts or len(used) != int(swaps[t].sum()):
            raise ValueError("incomplete hand permutation")
    return dict(
        key=folder.name, digest=receipts[0]["active_sha256"], writes=T,
        carried=sum(paths.values()), directed_crossings=int(swaps.sum()),
        paths_by_length={str(k): paths[k] for k in sorted(paths)},
        eligible_simple_routes_per_write=eligible,
        whole_returns=sum(r["route"][0] == r["route"][-1] and
                          r["closed_indices"] == [0, len(r["route"])-1] for r in loops),
        closed_intervals=len(loops), loops=loops,
    )


def run():
    archive = json.loads((law.HERE / "manifest.json").read_bytes())
    trials = [trial(law.HERE / "records" / key) for key in archive]
    for row in trials:
        if row["digest"] != archive[row["key"]]["receipts"][0]["active_sha256"]:
            raise ValueError("different active record")
    totals = {k: sum(row[k] for row in trials) for k in
              ("writes", "carried", "directed_crossings", "whole_returns", "closed_intervals")}
    return dict(totals=totals, trials=trials)


if __name__ == "__main__":
    result = run()
    (law.HERE / "loops.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print(result["totals"])
