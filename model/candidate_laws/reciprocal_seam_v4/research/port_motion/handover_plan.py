"""Receive the emitted stock after finite filtering. Hold out the destination records."""

from math import cos, sqrt

from ..pair_guide import plan
from . import predict

ROUNDS = 128
TRIALS = 2**32
SEED = 1297
STOP = 140
MIN_YIELD = .01


def predict_delivery():
    src = predict.forecast()
    cal = plan.calibrate()
    m = src["price"]
    # The reference visits home and tip for one count each.
    e = [4.5*z for z in cal["unit"]]
    amp = (cos(m[1]-e[0])**ROUNDS, cos(m[0]-e[1])**ROUNDS)
    leak = .785**ROUNDS
    tail = leak/MIN_YIELD
    path = (amp[0]**4/81, amp[1]**4/81)
    rows = []
    for r in src["rows"]:
        w, v = r["upper"]
        keep = (1-v)*amp[0]**2/6, (1-w)*amp[1]**2/6+leak
        rows.append(dict(load=r["load"], side=r["side"], keep=keep))
    g = sum(cal["gain"])/2
    far = plan.arrival(sum(m)/2, g, STOP)
    eps = STOP*(m[1]-m[0]+2*(cal["gain"][1]-cal["gain"][0]))+2*sqrt(tail)+1e-7
    return dict(rows=rows, price=m, tail=tail, far=(far-eps, far+eps),
                order=(path[0]-1e-6, path[1]+1e-6), dark=1e-9)
