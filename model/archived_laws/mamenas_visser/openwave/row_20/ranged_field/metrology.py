"""Earn the clock distance with the row-21 relay and register the spherical owner geometry."""
from collections import deque
from pathlib import Path

import numpy as np

from model.executable_model import carrier
from ...row_21.radar_frames.rail import BANK, decode_rails

CARRIERS = Path(carrier.__file__).resolve().parent / "carriers"
TRIALS = 32


def shortest_routes(board):
    parent = np.full(board.n, -1, int)
    depth = np.zeros(board.n, int)
    queue = deque([0])
    parent[0] = 0
    while queue:
        site = queue.popleft()
        for other in board.neighbours[site]:
            if parent[other] < 0:
                parent[other] = site
                depth[other] = depth[site]+1
                queue.append(other)
    if min(parent) < 0:
        raise ValueError("a station has no route")
    routes = np.zeros((board.n, int(depth.max())+1), int)
    for site in range(1, board.n):
        loc = site
        for t in range(depth[site], 0, -1):
            routes[site, t] = loc
            loc = parent[loc]
    if any(abs(depth[i]-depth[j]) > 1 for i,j in board.seams):
        raise ValueError("a physical seam skips an earlier front")
    return parent, depth, routes


def pulse(board, rng):
    parent, depth, routes = shortest_routes(board)
    ids = np.arange(board.n)
    bits = rng.integers(0, 2, (board.n,TRIALS), dtype=np.int8)
    keys = rng.integers(0, 2, bits.shape, dtype=np.int8)
    message = bits.copy()
    alive = np.ones_like(bits, dtype=bool)
    reported = np.full_like(bits, -1)
    reported[0] = keys[0]
    elapsed = np.full(bits.shape, -1, int)
    elapsed[0] = 0
    hist = {}
    sample = [int(np.flatnonzero(depth == d)[0]) for d in range(1, int(depth.max())+1)]
    previous = np.zeros(board.n, int)
    ray, orth = np.eye(6)[:2]
    bright = float((1-abs(np.vdot(ray,orth))**2)/2)
    for epoch in range(1, 2*int(depth.max())+1):
        legs = np.flatnonzero(2*depth >= epoch)
        t = np.minimum(epoch, 2*depth[legs]-epoch)
        dest = routes[legs, t]
        departure = previous[legs]
        if not np.all((parent[departure] == dest) | (parent[dest] == departure)):
            raise ValueError("an optical hop missed the original carrier")
        which, attempt = np.nonzero(alive[legs])
        origin = legs[which]
        incoming = message[origin, attempt]
        signs = rng.binomial(BANK, bright, len(origin))
        decoded = decode_rails(np.where(incoming == 0, signs, 0), np.where(incoming == 1, signs, 0))
        alive[origin, attempt] = decoded >= 0
        success = decoded >= 0
        message[origin[success],attempt[success]] = decoded[success]
        for s in sample:
            if epoch <= 2*depth[s]:
                at = np.searchsorted(legs, s)
                # The flattened active labels are in station order.
                cut = np.searchsorted(origin, [s, s+1])
                word = signs[cut[0]:cut[1]]
                hist.setdefault(str(s), []).append([int(departure[at]), int(dest[at]),
                                                    np.bincount(word,minlength=BANK+1).tolist()])
        remote = legs[dest == legs]
        message[remote] ^= keys[remote]
        home = legs[dest == 0]
        reported[home] = np.where(alive[home], bits[home]^message[home], -1)
        elapsed[home] = np.where(alive[home], epoch, -1)
        previous[legs] = dest
    tags = np.stack([[np.sum((keys==k) & (reported==v),axis=1) for v in (0,1,-1)] for k in (0,1)],axis=1)
    tags = tags.transpose(2,1,0)
    if np.any((reported>=0) & (reported!=keys)) or np.min(np.sum(reported>=0,axis=1)) == 0:
        raise ArithmeticError("private target tags were not resolved")
    obtained = elapsed.max(axis=1)
    if not np.array_equal(obtained, 2*depth):
        raise ArithmeticError("range disagrees with separately measured pulse duration")
    cut = decode_rails(rng.binomial(BANK,0.0,TRIALS), rng.binomial(BANK,0.0,TRIALS))
    return {"parent":parent.tolist(),"roundtrip_epochs":obtained.tolist(),
            "true_key_by_response_zero_one_erasure":tags.tolist(),"example_hop_bright_counts":hist,
            "cut_returns_erasures":[int(np.sum(cut>=0)),int(np.sum(cut<0))]}, obtained//2


def unit(v):
    return v/np.linalg.norm(v, axis=-1, keepdims=True)


def triangles(level):
    # Determine the numbering and winding of each root face's three corners using
    # its deposited corner-child directions. No field or electrical graph solve enters.
    with np.load(CARRIERS/"FEDERATION_LEVEL0.npz") as z:
        centres0 = z["cell_centers"]
    with np.load(CARRIERS/"FEDERATION_LEVEL1.npz") as z:
        centres1 = z["cell_centers"]
    golden = (1+np.sqrt(5))/2
    vertices = unit(np.array([np.roll([0.,x,y*golden],k) for k in range(3)
                              for x in (-1,1) for y in (-1,1)]))
    faces = vertices[(centres1.reshape(20,4,3)[:,:3] @ vertices.T).argmax(axis=2)]
    if np.max(abs(unit(faces.sum(axis=1))-centres0)) > 2e-13:
        raise ValueError("initial triangle table differs from deposited coordinates")
    for _ in range(level):
        middle = unit(faces + np.roll(faces,-1,axis=1))
        corners = [np.stack([faces[:,j],middle[:,j],middle[:,j-1]],axis=1) for j in range(3)]
        faces = np.stack([*corners,middle],axis=1).reshape(-1,3,3)
    if level == 1 and np.max(abs(unit(faces.sum(axis=1))-centres1)) > 2e-13:
        raise ValueError("subdivision changed a registered face")
    return faces


def angle_chart(board, level):
    faces = triangles(level)
    incidences = {}
    for i,f in enumerate(np.round(faces,11)):
        for j in range(3):
            edge = tuple(sorted([tuple(f[j]),tuple(f[j-1])]))
            incidences.setdefault(edge, []).append(i)
    if any(len(pair)!=2 for pair in incidences.values()):
        raise ValueError("a triangle edge has the wrong incidence")
    geometrical = {tuple(sorted(pair)) for pair in incidences.values()}
    native = {tuple(sorted((i//12,j//12))) for i,j in board.external}
    if geometrical != native:
        raise ValueError("deposited spherical chart and marker federation differ")
    centres = unit(faces.sum(axis=1))
    angle = np.arctan2(np.linalg.norm(np.cross(centres,centres[0]),axis=1),centres @ centres[0])
    return angle
