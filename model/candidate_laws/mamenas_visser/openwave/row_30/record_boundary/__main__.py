"""Determine which named observer can receive a contrast message on an inert seam."""
from collections import deque
from pathlib import Path
import math

import numpy as np

from model.executable_model import carrier
from ...clock_readout import run_cli
from ..polarized_front.front import START, launch, loss
from ..polarized_front.accessible.__main__ import edge_calibration
from ..polarized_front.__main__ import N, interval


def boundary(board):
    ray, signs, _ = launch()
    dist={START:0}
    # Earliest one-body read per emitted specimen, computed with no terminal detector inserted en route.
    read={START:loss(ray)}
    agenda=deque([START])
    while agenda:
        u=agenda.popleft()
        for v in board.neighbours[u]:
            defect=edge_calibration(u%12,v%12)/(4*len(board.seams))
            if not defect:
                continue
            if v not in dist:
                dist[v]=dist[u]+1
                read[v]=0.
                agenda.append(v)
            if dist[v]==dist[u]+1:
                read[v]+=read[u]*defect
    live=set(dist)
    outer=sorted((u,v) for u in live for v in board.neighbours[u] if v not in live)
    touched=live | {v for _,v in outer}
    all_outer_edges=[(u,v) for u,v in board.seams if u not in live and v not in live]
    row={"cells":board.cells,"live_material_ports":len(live),"component_owners":len({u//12 for u in live}),
         "one_sided_boundary_gates":len(outer),"ports_with_a_possible_material_or_incident_notice":len(touched),
         "owners_with_a_possible_material_or_incident_notice":len({u//12 for u in touched}),
         "gates_with_two_always_blank_endpoints":len(all_outer_edges),"registered_boundary":None}
    if outer:
        u,v=min(outer,key=lambda edge:(dist[edge[0]],edge))
        row["registered_boundary"]={"interior_port":u,"outside_port":v,"earliest_stop":dist[u]+1,
                                   "negative_per_emitted":read[u]/(2*len(board.seams)),
                                   "terminal_outside_material_excitation":0}
    return row


def run():
    summaries=[boundary(board) for board in (carrier.cell(),*(carrier.federation(i) for i in range(3)))]
    _, signs, _=launch()
    emission=sum(signs)
    labs=[]
    for seed in (3009917,3009941):
        rng=np.random.default_rng(seed)
        settings=[]
        for board in (carrier.federation(i) for i in range(3)):
            row=next(v for v in summaries if v["cells"]==board.cells)
            for control in (False,True):
                # The blank arm uses the same herald-frequency coin solely to match exposure.
                clicked=0. if control else row["registered_boundary"]["negative_per_emitted"]
                scheduled=1/len(board.seams)
                p=[1-emission,emission*(1-scheduled),emission*(scheduled-clicked),emission*clicked]
                counts=rng.multinomial(N,p)
                lo,hi=interval(int(counts[3]))
                if not lo<=p[-1]<=hi:raise ArithmeticError("Shared boundary sign outside registered interval")
                settings.append({"cells":board.cells,"preparation":"matched blank" if control else "actual emission",
                                 "probabilities":p,"counts":counts.tolist(),"negative_interval_99":[lo,hi]})
        labs.append({"seed":seed,"settings":settings})
    return {"schema":"oph.mv.shared_boundary_sign.v1","shots_per_bank":N,
            "bins":["no emission or blank exposure rejected","another gate","registered gate plus","registered gate minus"],
            "boards":summaries,"labs":labs}


if __name__=="__main__":
    run_cli(Path(__file__),run)
