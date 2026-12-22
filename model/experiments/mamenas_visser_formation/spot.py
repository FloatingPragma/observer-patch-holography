"""From fresh triangle coordinates and six-level registers, check geographically spread archive rows."""

import argparse
from functools import cache
import json
from pathlib import Path
import sys

import numpy as np
from model.candidate_laws.mamenas_visser import candidate as mv
from .geometry import check_receipt
from .reader import peer, read
from .reference import BASE, EFFECT, X, Y, draw, operators, word


def verify(folder, level, sim, follow=False):
    sys.path.insert(0, str(sim.resolve()))
    from oph_model_sim import boards, bigboard

    vertices, faces, _, _ = bigboard._level0()
    cfg = json.loads((folder / "protocol.json").read_text())
    seed, width = BASE + level, 4**level

    @cache
    def triangle(depth, c):
        if not depth:
            return vertices[faces[c]]
        parent, k = divmod(c, 4)
        v = triangle(depth - 1, parent)
        mid = v + v[[1, 2, 0]]
        mid /= np.sqrt(np.einsum("ij,ij->i", mid, mid))[:, None]
        chosen = mid if k == 3 else np.stack([v[k], mid[k], mid[(k - 1) % 3]])
        return boards._clean(boards._clean(chosen))

    @cache
    def centre(c):
        v = triangle(level, c).sum(axis=0)
        return v / np.linalg.norm(v)

    @cache
    def gates(c):
        others = [peer(cfg, level, c, j)[0] for j in range(3)]
        points = np.stack([centre(i) for i in (c, *others)])
        scores = bigboard._scores(points, np.array([[1, 2, 3]]), 0, 1)
        ports = scores.astype(np.float32).argmax(axis=1)
        if len(set(ports.tolist())) != 3 or bigboard._fragile(
            scores, scores.astype(np.float32), ports
        ):
            raise ArithmeticError("Ambiguous sampled gateway")
        return ports

    @cache
    def after_inside(c):
        r = read(folder, level, c)
        w = word(seed, c, 0)
        assert [(w >> p) & 1 for p in range(12)] == r["first_sectors"]
        rho = [np.outer(Y, Y) if (w >> p) & 1 else np.outer(X, X) for p in range(12)]
        for i, (p, q) in enumerate(mv.LABELLING):
            negative = draw(seed, c, i + 1, (1 - np.trace(rho[p] @ rho[q]).real) / 2)
            assert 1 - 2 * int(negative) == r["internal_AB_sign"][i]
            op = operators(p, q, int(negative))
            rho[p], rho[q] = mv.channel(op, rho[p]), mv.channel(op, rho[q])
        for p in range(12):
            prob = mv.probability(rho[p], EFFECT)
            assert draw(seed, c, 32 + p, prob) == r["internal_reader_A"][p]
            assert draw(seed, c, 48 + p, prob) == r["internal_reader_B"][p]
        return r, rho

    @cache
    def earlier_gateway(c, j):
        r, own = after_inside(c)
        event = r["external"][j]
        other = event["peer_cell"]
        p, q = event["port"], event["peer_port"]
        a, b = own[p], after_inside(other)[1][q]
        for sign in event["AB_sign"]:
            op = operators(p if c < other else q, q if c < other else p, int(sign < 0))
            a, b = mv.channel(op, a), mv.channel(op, b)
        return a

    @cache
    def after_second_inside(c):
        r, initial = after_inside(c)
        own = list(initial)
        for j, entry in enumerate(r["external"]):
            own[entry["port"]] = earlier_gateway(c, j)
        second = r["second_sweep"]
        for i in reversed(range(30)):
            p, q = mv.LABELLING[i]
            neg = draw(seed, c, 192 + i, (1 - np.trace(own[p] @ own[q]).real) / 2)
            assert 1 - 2 * int(neg) == second["internal_AB_sign_by_seam"][i]
            op = operators(p, q, int(neg))
            own[p], own[q] = mv.channel(op, own[p]), mv.channel(op, own[q])
        for p in range(12):
            prob = mv.probability(own[p], EFFECT)
            assert second["internal_reader_A"][p] == draw(seed, c, 224 + p, prob)
            assert second["internal_reader_B"][p] == draw(seed, c, 240 + p, prob)
        return own

    # Corners, middle descendants and separate addresses in every root face.
    sample = sorted(
        {
            f * width + offset
            for f in range(20)
            for offset in [
                0,
                width - 1,
                width // 2,
                *[word(73219, f, j) % width for j in range(4)],
            ]
        }
    )
    checked = 0
    for c in sample:
        r, own = after_inside(c)
        for j, event in enumerate(r["external"]):
            g, k = peer(cfg, level, c, j)
            p, q = int(gates(c)[j]), int(gates(g)[k])
            assert (event["peer_cell"], event["port"], event["peer_port"]) == (g, p, q)
            a, b = (own[p], after_inside(g)[1][q])
            if follow:
                a, b = after_second_inside(c)[p], after_second_inside(g)[q]
                event = r["second_sweep"]["external"][j]
            lower = c < g
            for visit in range(4):
                prob = (1.0 - np.trace(a @ b).real) / 2
                neg = draw(
                    seed,
                    min(c, g),
                    (272 if follow else 80) + 4 * (j if lower else k) + visit,
                    prob,
                )
                assert (1 - 2 * int(neg)) == event["AB_sign"][visit]
                op = operators(p if lower else q, q if lower else p, int(neg))
                a, b = mv.channel(op, a), mv.channel(op, b)
                if visit in (0, 3):
                    pred = mv.probability(a, EFFECT)
                    tag = (304 if follow else 112) + 4 * j + (0 if visit == 0 else 2)
                    assert [draw(seed, c, tag + i, pred) for i in (0, 1)] == event[
                        f"readers_after_visit_{visit + 1}"
                    ]
                checked += 1
    return dict(
        level=level,
        sampled_cells=len(sample),
        internal_cells_replayed=after_inside.cache_info().currsize,
        root_faces_covered=20,
        external_endpoint_visits_checked=checked,
        mismatches=0,
        cell_ids=sample,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("level", type=int)
    ap.add_argument("--sim", type=Path, required=True)
    ap.add_argument("--follow", action="store_true")
    args = ap.parse_args()
    result = verify(args.folder, args.level, args.sim, args.follow)
    suffix = "spot2" if args.follow else "spot"
    check_receipt(args.folder / f"L{args.level}.{suffix}.json", result)
    print({k: v for k, v in result.items() if k != "cell_ids"})
