"""Finite first-visit source on real retained contacts with registered odometers."""
from functools import lru_cache
import math

import numpy as np
from model.executable_model import carrier
from ...row_20.three_guides.apparatus import cell_route


@lru_cache(maxsize=12)
def axis_field(boundary, maximum, dimension=3):
    """Full Dirichlet inverse via all transverse odd sine modes."""
    if not 0 < maximum < boundary or dimension not in (2, 3):
        raise ValueError("invalid first-hit source geometry")
    angle=math.pi*np.arange(1,2*boundary,2)/(2*boundary)
    value=4*np.sin(angle/2)**2
    transverse=(value[:,None]+value).ravel() if dimension==3 else value
    gamma=np.sort(2*np.arcsinh(np.sqrt(transverse)/2))
    unit=1/(2*np.sinh(gamma)*boundary**(dimension-1)*(1/12))
    reflected=np.exp(-2*boundary*gamma)
    off=unit/(1+reflected)
    diag=unit/(1-reflected**2)
    constant=float(np.sum(diag*(1+reflected**2)))

    def moment(weight, distance):
        # Dropping a term beyond this threshold costs at most
        # exp(-48)*sum(weight). This also applies when the guide is short.
        stop=np.searchsorted(gamma,48/distance,side="right")
        return float(np.sum(weight[:stop]*np.exp(-distance*gamma[:stop])))

    visits=[]
    diagonal=[]
    for r in range(1,maximum+1):
        visits.append(moment(off,r)-moment(off,2*boundary-r))
        diagonal.append(constant-moment(diag,2*(boundary-r))-moment(diag,2*(boundary+r)))
    visits=np.asarray(visits)
    diagonal=np.asarray(diagonal)
    error=4*math.exp(-48)*float(np.sum(diag))
    return visits/diagonal,1/diagonal,visits,error


def first_rail(board, cell_count):
    """Same increasing-order cell path and oriented twelve-station construction."""
    gateways={}
    neighbors={k:[] for k in range(board.cells)}
    for a,b in board.external:
        x,y=a//12,b//12
        gateways[x,y],gateways[y,x]=a%12,b%12
        neighbors[x].append(y)
        neighbors[y].append(x)

    def extend(path):
        if len(path)==cell_count:
            return path
        for nxt in sorted(neighbors[path[-1]]):
            if nxt not in path:
                found=extend((*path,nxt))
                if found:return found
        return ()

    owners=extend((0,))
    if not owners:raise ValueError("no claimed physical rail")
    rail=[]
    for i,x in enumerate(owners):
        left=gateways[x,owners[i-1]] if i else None
        right=gateways[x,owners[i+1]] if i+1<len(owners) else None
        if left is None:left=next(j for j in range(12) if j!=right)
        if right is None:right=next(j for j in range(12) if j!=left)
        rail.extend(12*x+j for j in cell_route(left,right))
    rail=rail[:-1]
    assert len(set(rail))==len(rail)
    edges=set(board.seams)
    assert all(tuple(sorted((a,b))) in edges for a,b in zip(rail,rail[1:]))
    return rail


def folded_index(coordinate, half):
    """Convert a signed logical coordinate to the actual real tag station."""
    tick=(coordinate+half)%(4*half)
    return min(tick,4*half-tick)
