"""Portable OpenWave headless OW-30 observer circuit. Run with Python 3.10+."""
import cmath
from collections import deque
import json
import math

# Published icosahedral cell and the eight native gateways of the 20-owner
# federation. Ports are 12*owner+local. The enrolled address is A=1, B=0.
INTERNAL = ((0,1),(0,5),(0,7),(0,10),(0,11),(1,5),(1,7),(1,8),(1,9),(2,3),
            (2,4),(2,6),(2,10),(2,11),(3,4),(3,6),(3,8),(3,9),(4,5),(4,9),
            (4,11),(5,9),(5,11),(6,7),(6,8),(6,10),(7,8),(7,10),(8,9),(10,11))
CELLS = (0,1,2,3,4,7,16,6)
GATEWAYS = ((10,20),(14,24),(32,46),(37,50),(56,94),(85,194),(80,192),(1,82))
BOOK = 2**36
AB_PLUS = 64788747714  # the two like-stock banks each returned BOOK positive signs
S = (4*(1-AB_PLUS/BOOK))**.5


def dot(u, v):
    return sum(x.conjugate()*y for x,y in zip(u,v))


def cross(u, v):
    return [u[(j+1)%3]*v[(j+2)%3]-u[(j+2)%3]*v[(j+1)%3] for j in range(3)]


def normalized(v):
    return [x/math.sqrt(dot(v,v).real) for x in v]


def native_frames(s):
    golden = (1+5**.5)/2
    u, v = (0,1,golden), (1,golden,0)
    axis = [(s*(x+y)/4+s*s*z/8) for x,y,z in zip(u,v,cross(u,v))]
    angle = -math.pi/5*math.sqrt(dot(axis,axis).real)
    axis = normalized(axis)
    seed = [0.,0.,0.]
    seed[min(range(3), key=lambda i:abs(axis[i]))] = 1.
    r = normalized(cross(axis, seed))
    l = [-1j*x for x in cross(axis,r)]
    def rotate(vector):
        return [math.cos(angle)*x+math.sin(angle)*y+(1-math.cos(angle))*a*dot(axis,vector)
                for x,y,a in zip(vector,cross(axis,vector),axis)]
    return (r,l), rotate


def compiler():
    adjacent = {12*c+j:set() for c in CELLS for j in range(12)}
    for a,b in [*( (12*c+x,12*c+y) for c in CELLS for x,y in INTERNAL), *GATEWAYS]:
        adjacent[a].add(b)
        adjacent[b].add(a)
    data = {12*c+j for c in CELLS for j in (0,1)}
    swaps = []
    def group(u,v):
        owners = {u//12,v//12}
        queue = deque([(u,)])
        seen = {u}
        while queue:
            path = queue.popleft()
            if path[-1] == v:
                break
            for b in sorted(adjacent[path[-1]]-seen):
                if b//12 in owners:
                    seen.add(b)
                    queue.append((*path,b))
        else:
            raise ValueError("missing native route")
        occupied = set(data)
        parked = []
        for a in path[1:-1]:
            if a in occupied:
                b = min(x for x in adjacent[a] if x//12 in owners and x not in occupied and x not in path)
                parked.append((a,b))
                occupied.remove(a)
                occupied.add(b)
        head = list(zip(path[:-2],path[1:-1]))
        for a,b in head:
            occupied.remove(a)
            occupied.add(b)
        a,b = path[-2:]
        x,z = sorted(x for x in adjacent[a] if x//12 in owners and x not in occupied)[:2]
        return parked+head+[(a,x),(a,b),(a,z),(x,a),(a,b),(z,a)]+head[::-1]+parked[::-1]
    for j,c in enumerate(CELLS):
        swaps.extend(group(12*c+1,12*c))
    for parity in (0,1):
        for j in range(parity,len(CELLS),2):
            swaps.extend(group(12*CELLS[j]+1,12*CELLS[(j+1)%len(CELLS)]))
    labels = {i:i for i in adjacent}
    for a,b in swaps:
        if b not in adjacent[a] or (labels[a] in data) == (labels[b] in data):
            raise ValueError("bad retained-stock tagged handoff")
        labels[a],labels[b] = labels[b],labels[a]
    return swaps


def flight(source, frames, rotate, swaps):
    field = {}
    for c,vector in zip(CELLS,source):
        v = rotate(vector)
        for j,ray in enumerate(frames):
            field[12*c+j] = [x*dot(ray,v)/2 for x in ray]
    for a,b in swaps:
        field[a],field[b] = field.get(b,(0,0,0)),field.get(a,(0,0,0))
    return [[(x+y)/2 for x,y in zip(field[12*c],field[12*c+1])] for c in CELLS]


def run():
    frames, rotate = native_frames(S)
    swaps = compiler()
    w = (1-2**-20)**len(swaps)
    x = frames[0]
    # Rest is read against the other transverse Cartesian ray in the same
    # local SO(3) turn. No moving return enters this reading.
    g = math.acos(dot(x,rotate(x)).real)
    result = []
    for winding in (0,1,-1,2):
        phase = [cmath.exp(2j*math.pi*winding*j/len(CELLS)) for j in range(len(CELLS))]
        ramp = [a/len(CELLS)**.5 for a in phase]
        q = cmath.phase(sum(a.conjugate()*b for a,b in zip(ramp,ramp[1:]+ramp[:1])))
        arm_means = []
        for operations in (swaps, ()):
            values = []
            for ray in frames:
                source = [[z*v for v in ray] for z in ramp]
                out = flight(source,frames,rotate,operations)
                values.append(sum(dot(a,b) for a,b in zip(source,out)))
            arm_means.append(sum(values).real/2)
        coherent, bypass = [math.acos(max(-1.,min(1.,4*z))) for z in arm_means]
        result.append({"winding":winding,"spatial_phase":round(q,8),
                       "routed_phase":round(coherent,8),"bypassed_phase":round(bypass,8),
                       "raw_routed_signed_mean":round(w*arm_means[0],8),
                       "finite_shell_residual":round(math.cos(coherent)-math.cos(g)*math.cos(q),12)})
    return {"source":"retained native sign and tag records, one prepared ring",
            "cells":list(CELLS),"native_handoffs":len(swaps),"primitive_timeout_cap":20,
            "mass_phase":round(g,8),"matter_admission_per_epoch":round(w/16,9),"returns":result}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
