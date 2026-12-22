"""Connected phase on two edges and all registered same-calendar fragment placements."""
from itertools import combinations, product
import math

import numpy as np

from .instrument import (ADDRESS, STATIONS, angles, bank_counts, num, prepare_words,
                         transfer_read, width_support)


CHANNELS = {
    "2H_n": ((1, 1), ((1, 0), (0, 1))),
    "3H_n": ((1, 2), ((1, 1), (0, 1))),
    "3He_p": ((2, 1), ((1, 1), (1, 0))),
    "4He_p": ((2, 2), ((1, 2), (1, 0))),
    "4He_n": ((2, 2), ((2, 1), (0, 1))),
    "6He_2n": ((2, 4), ((2, 2), (0, 1), (0, 1))),
    "6He_nn_cluster": ((2, 4), ((2, 2), (0, 2))),
}


def word_label(word):
    return "".join(map(str, word))


def primary(apparatus):
    output = {}
    for p, n in ((0., 1.), (1., 0.), (0., 0.), (1., 1.)):
        label = f"{int(p)}{int(n)}"
        panels = {}
        for station in ("exact", *STATIONS):
            setups = {"joined":[[p,n],[.5,.5]], "separated":[[p,.5],[.5,n]]}
            data = {}
            for arm, sites in setups.items():
                matrices = np.concatenate([apparatus.cycle(s,station,"edge",i)
                                           for i,s in enumerate(sites)])
                wave = {}
                gaps = {}
                for a,b in product(range(2),repeat=2):
                    word = ([int(p),int(n),a,b] if arm == "joined" else
                            [int(p),a,b,int(n)])
                    one,z = transfer_read(matrices,word)
                    wave[f"{a}{b}"] = z
                    gaps[f"{a}{b}"] = num(sum(one))
                arm_data = {"width_by_blank_word":gaps}
                if station != "exact":
                    for study,words in (("balanced",("01","10")),("independent",("00","01","10","11"))):
                        arm_data[study] = bank_counts((station,"edge",label,arm,study),
                                                      {w:wave[w] for w in words},(1,4))
                data[arm] = arm_data
            arms = [a["width_by_blank_word"] for a in data.values()]
            differences = {w:num(arms[0][w]-arms[1][w]) for w in arms[0]}
            data["connected_by_matched_blank_word"] = differences
            data["unrestricted_ground_difference"] = num(max(arms[0].values())-max(arms[1].values()))
            panels[station] = data
        output[label] = panels
    return output


def layouts(composition,p_sector):
    z,n=composition
    for protons in combinations(ADDRESS[:z+n], z):
        occ = [.5]*12
        for a in ADDRESS[:z+n]:
            occ[a] = p_sector if a in protons else 1-p_sector
        yield tuple(occ)


def extrema(arms,apparatus,reverse):
    """Ground in each arm is the largest supported lifted width across all registered layouts."""
    rows = []
    for sites in arms:
        flat = sum(sites,())
        levels = angles([apparatus.cycle(s,"exact","cell",i,reverse) for i,s in enumerate(sites)])
        blanks = flat.count(.5)
        support = [width_support(levels,flat,h) for h in {blanks//2,(blanks+1)//2}]
        rows.append([min(x[0] for x in support),max(x[1] for x in support)])
    return [num(min(x[0] for x in rows)),num(max(x[1] for x in rows))], len(rows)


def acquisition(apparatus,arms,key,reverse):
    out = {}
    for arm,sites in zip(("joined","separated"),arms,strict=True):
        flat = sum(sites,())
        arm_data = {}
        for station in STATIONS:
            transfers = np.concatenate([apparatus.cycle(s,station,"cell",i,reverse)
                                        for i,s in enumerate(sites)])
            waves, widths = {}, {}
            for word in prepare_words(flat):
                theta,z=transfer_read(transfers,word)
                w=word_label(word)
                waves[w]=z
                widths[w]=num(sum(theta))
            arm_data[station] = {"width_by_word":widths,
                                 "ramsey":bank_counts((*key,arm,station),waves,(1,3))}
        out[arm] = arm_data
    return out


def full_cell(apparatus):
    surveys = {}
    empty = (.5,)*12
    for name,(parent,fragments) in CHANNELS.items():
        data = {}
        for p_bit,reverse in product((0,1),(False,True)):
            groups = len(fragments)
            joined = [(w,)+(empty,)*(groups-1) for w in layouts(parent,p_bit)]
            separate = list(product(*(layouts(f,p_bit) for f in fragments)))
            js,nj = extrema(joined,apparatus,reverse)
            ss,ns = extrema(separate,apparatus,reverse)
            key = f"P{p_bit}/{'descending' if reverse else 'ascending'}"
            row = {"joined_registered_support":js,"separated_registered_support":ss,
                   "joined_placements":nj,"separated_placements":ns,
                   "connected_ground_span":num(js[1]-ss[1])}
            if p_bit == 0 and not reverse:
                row["fixed_first_layout"] = [list(sum(joined[0],())),list(sum(separate[0],()))]
                row["finite_fixed_layout"] = acquisition(apparatus,
                    (joined[0],separate[0]),(name,key),reverse)
            data[key] = row
        surveys[name] = data
    return surveys
