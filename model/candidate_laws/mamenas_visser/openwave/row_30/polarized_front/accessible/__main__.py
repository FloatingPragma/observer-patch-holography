"""Determine exactly which native seams can carry this material polarization."""
from collections import Counter, deque
from functools import cache
from hashlib import sha256
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier
from ....clock_readout import run_cli
from ..front import BLANK, SECOND, START, active, launch, levels, loss, pure


@cache
def edge_calibration(a, b):
    vectors, conjugate = law.port_vectors()
    inert = np.array_equal(vectors[a],-vectors[b])
    generators = law.generators(vectors,conjugate)
    mean, commutator = law.seam_terms(generators[a],generators[b])
    ident = np.eye(6)
    iszero = np.count_nonzero(mean)==np.count_nonzero(commutator)==0
    if inert != iszero:
        raise ArithmeticError("Seam generator and opposite-port labels disagree")
    if inert:
        if any(not np.array_equal(law.seam_unitary((mean,commutator),s),ident) for s in (0.,.25,.75,math.sqrt(2))):
            raise ArithmeticError("Nominally inert gateway turned delivered material")
    # Sum both direction-specific probabilities on the actual complete analyzer.
    q = sum(float(np.linalg.norm((active(i,j) @ BLANK)[1:])**2) for i,j in ((a,b),(b,a)))
    if (q == 0) != inert:
        raise ArithmeticError("The fixed Cartesian polarizer has an extra dark seam")
    return q


def through(board):
    ray, signs, _ = launch()
    adj = [[] for _ in range(board.n)]
    inert = []
    for a,b in board.seams:
        p = edge_calibration(a%12,b%12)/(4*len(board.seams))
        if p:
            adj[a].append((b,p))
            adj[b].append((a,p))
        else:
            inert.append([a,b])
    distance = {START:0}
    logweight = {START:math.log(sum(signs)*loss(ray))}
    wave = deque([START])
    while wave:
        a = wave.popleft()
        for b,probability in adj[a]:
            if b not in distance:
                distance[b] = distance[a]+1
                logweight[b] = -np.inf
                wave.append(b)
            if distance[b] == distance[a]+1:
                logweight[b] = np.logaddexp(logweight[b],logweight[a]+math.log(probability))
    unvisited = set(range(board.n))
    sizes = []
    while unvisited:
        seen = {min(unvisited)}
        queue = deque(seen)
        while queue:
            a = queue.popleft()
            for b,_ in adj[a]:
                if b not in seen:
                    seen.add(b)
                    queue.append(b)
        unvisited -= seen
        sizes.append(len(seen))
    geometric = levels(board)
    groups = []
    for d,shell in enumerate(geometric):
        residual = [distance[b]-d for b in shell if b in distance]
        dest = shell[0]
        groups.append({"geometric_distance":d,"population":len(shell),"unreachable":len(shell)-len(residual),
                       "longer_first_paths":sum(v>0 for v in residual),"maximum_extra_offers":max(residual,default=None),
                       "recipient":dest,"first_accessible_stop":distance.get(dest),
                       "first_probability_log10":float(logweight[dest]/math.log(10)) if dest in distance else None})
    example = None
    if inert:
        a,b = inert[0]
        mean,comm = law.seam_terms(law.generators(*law.port_vectors())[a%12],law.generators(*law.port_vectors())[b%12])
        ops = law.kraus(law.seam_unitary((mean,comm),math.sqrt(2)))
        source = np.kron(pure(SECOND),pure(BLANK))
        click = np.eye(6)-pure(BLANK)
        readings = []
        for exchange in (0.,1.):
            delivered = law.exchange_control(ops,source,exchange)
            readings.append(law.probability(law.marginals(delivered)[1],click))
        swap = np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
        example = {"seam":[a,b],"ab_negative_if_opposed":law.probability(source,(np.eye(36)-swap)/2),
                   "remote_orthogonal_native_and_exchanged":readings}
    return {"cells":board.cells,"ports":board.n,"edges":len(board.seams),"zero_turn_gateways":inert,
            "reachable_ports":len(distance),"component_ports_by_multiplicity":dict(sorted(Counter(sizes).items())),
            "geometric_radius":len(geometric)-1,
            "material_radius":max(distance.values()),"inert_gateway_control":example,"shells":groups}


def run():
    here = Path(__file__).resolve().parent
    return {"schema":"oph.mv.first_accessible_front.v1","geometric_receipt_sha256":
            sha256((here.parent/"results.json").read_bytes()).hexdigest(),
            "boards":[through(b) for b in (carrier.cell(),*(carrier.federation(i) for i in range(3)))]}


if __name__=="__main__":
    run_cli(Path(__file__),run)
