"""Registered initial doors. Each later choice belongs to the service rule."""
from itertools import product

ORIGIN = 18
CASES = (
    ((7,16,33,52,35),
     ((9,2,9), (9,20,9,2,9), (9,20,39,20,9,2,9))),
    ((9,20,37,56,35),
     ((7,16,7), (7,0,7,16,7), (7,0,5,0,7,16,7))),
    ((7,0,3,8,19,6,1,2,9),
     ((35,52,79,52,35,56,35), (35,52,79,110,79,52,35,56,35),
      (35,52,79,108,81,54,33,52,35,56,35))),
)


def schedule():
    for i, sign, offset in product(range(3), (1,-1), (-2,0,2)):
        loop, choices = CASES[i]
        signal = loop[::sign]
        ref = choices[1+offset//2]
        assert len(ref)==len(signal)+offset and not set(ref).intersection(signal)
        yield f"{i}/{sign}/{offset}", (ORIGIN,*signal,ORIGIN), (ORIGIN,*ref,ORIGIN)


def enrol(doors, signal, ref):
    # Only one ordered pair of cyclic issues uses these two outgoing doors.
    t = doors[ORIGIN]
    start, = [k for k in range(3) if {t[k],t[(k+1)%3]} == {signal[1],ref[1]}]
    initial = {ORIGIN:start}
    for route in (signal,ref):
        for u,v in zip(route[1:],route[2:]):
            initial.setdefault(u, doors[u].index(v))
    return initial
