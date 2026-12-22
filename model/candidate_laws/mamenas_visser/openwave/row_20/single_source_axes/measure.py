"""Single-constituent transfer to held work meters with independently clocked radar."""
import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path

from model.executable_model import federation
from ...row_21.radar_frames.rail import BANK, decode_rails
from ..charge_transfer import __main__ as charge
from ..comparison_green.instrument import occupation, schedule

HERE = Path(__file__).resolve().parent
AGES = 4096


def radar(board, origin, rng):
    distance, parent = shortest_path(board.adjacency(), directed=False, unweighted=True,
                                     indices=origin, return_predecessors=True)
    rows = []
    for target in range(board.n):
        path = [target]
        while path[-1] != origin:
            path.append(int(parent[path[-1]]))
        route = path[::-1] + path[1:]
        key = rng.integers(2, size=32)
        challenge = rng.integers(2, size=32)
        message = challenge.copy()
        alive = np.ones(32, dtype=bool)
        for tick, (left, right) in enumerate(zip(route, route[1:]), 1):
            assert right in board.neighbours[left]
            signs = rng.binomial(BANK, 0.5, len(key))
            word = decode_rails(np.where(message == 0, signs, 0), np.where(message == 1, signs, 0))
            alive &= word >= 0
            message = np.where(word >= 0, word, 0)
            if tick == len(path) - 1:
                message ^= key
        if target == origin:
            message ^= key
        assert alive.any() and np.array_equal((message ^ challenge)[alive], key[alive])
        rows.append([len(route)-1, int(alive.sum()), int((~alive).sum())])
    assert np.array_equal(distance, np.array(rows)[:, 0]/2)
    return rows


def acquire():
    board = federation(0)
    distances = shortest_path(board.adjacency(), directed=False, unweighted=True).astype(int)
    source = 0
    reference = int(distances[0].argmax())
    axes = max(combinations(sorted(map(int,board.neighbours[0])),3),
               key=lambda triple: sorted(distances[a,b] for a,b in combinations(triple,2)))
    menu = schedule(board)
    weight = AGES/(2*len(menu))
    avg, _ = occupation(board, [source,reference], AGES, menu)
    # Independent finite Poisson equation with finite-window terminal correction.
    step = np.eye(board.n) - board.laplacian().toarray()/(2*len(menu))
    delta = np.eye(board.n)[source] - np.eye(board.n)[reference]
    rhs = delta - np.linalg.matrix_power(step, AGES) @ delta
    potential = np.r_[np.linalg.solve(board.laplacian().toarray()[:-1,:-1], rhs[:-1]),0.]
    potential -= potential.mean()
    np.testing.assert_allclose(potential, weight*(avg[:,0]-avg[:,1]), atol=1e-12)
    material = charge.sources()[0]["marked"]
    marked = [charge.mark(x) for x in material["word"]]
    host = [charge.mark(x) for x in material["host"]]
    stations = []
    for seed in (201791,201793):
        rng = np.random.default_rng(seed)
        clocks = {o:radar(board,o,rng) for o in (source,reference,*axes)}
        def length(a,b):
            return clocks[a][b][0]/2
        gram = [[(length(source,a)**2+length(source,b)**2-length(a,b)**2)/2
                 for b in axes] for a in axes]
        unit = charge.balance.read([1],[0,0,0],"distributed",rng)
        local = charge.source_balance(material,unit,rng)
        def work(port, connected=True):
            signals = []
            for i,j in ((0,1),(1,0)):
                p = float(np.mean([a*avg[port,i]+b*avg[port,j] for a,b in zip(marked,host)]))
                signals.append(charge.remote(p,rng,field=connected))
            result = charge.times(charge.ratio(charge.minus(signals[0]["work_in_bins"],signals[1]["work_in_bins"]),
                                               unit["raw"]["work_odd"]),weight)
            return {"reading":result,"banks":[s["work_clock"] for s in signals]}
        near = {a:work(a) for a in axes}
        def shape(port):
            return 1/length(source,port)-1/length(reference,port)
        gain = charge.times(near[axes[0]]["reading"],1/shape(axes[0]))
        held = []
        for radius in (2,4,6,8,10):
            choices = [p for p in range(board.n) if length(source,p)==radius and p!=reference]
            for p in sorted({min(choices,key=lambda v:length(a,v)) for a in axes}):
                observation = work(p)
                prediction = charge.times(gain,shape(p))
                graph = charge.times(local["in_unit"],potential[p])
                residual = charge.minus(observation["reading"],prediction)
                graph_residual = charge.minus(observation["reading"],graph)
                held.append(dict(port=p,r=radius,s=length(reference,p),work=observation,
                                 inverse_range=prediction,inverse_residual=residual,
                                 finite_residual=graph_residual))
        stations.append(dict(seed=seed,range_records=clocks,gram=gram,
                             gram_eigenvalues=np.linalg.eigvalsh(gram).tolist(),
                             positive_unit=unit,source_charge=local,near=near,gain=gain,
                             held=held,cut=work(axes[0],False)))
    return dict(source=source,reference=reference,axes=axes,source_bits=marked,reference_bits=host,
                ages=AGES,stations=stations)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    data = json.dumps(acquire(), indent=2, allow_nan=False) + "\n"
    path = HERE/"records.json"
    if args.write:
        path.write_text(data)
    elif data != path.read_text():
        raise SystemExit("Stored records differ")
