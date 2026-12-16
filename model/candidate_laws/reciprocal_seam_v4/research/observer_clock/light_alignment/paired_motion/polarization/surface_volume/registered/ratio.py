"""Compare dimensionless charge readings without matching clock durations."""

import json
from dataclasses import replace
from hashlib import sha256

import numpy as np
from flint import arb, ctx

from ........openwave.row_23 import price_bound, transfer_scale
from .... import survey
from ....bulk import repeat
from ..matching import limit
from . import crossing, observe, predict


def ratio(records, error):
    """Four real-input end rates. No phase unwrapping or waiting angle."""
    (x, z), (u, w) = [[2*arb(str(p), str(error))-1 for p in row] for row in records]
    if not z < 1:
        raise ValueError("Unresolved departure")
    return -(u+x*(w-z)/(1-z))/(4*(1-z))


def orientation(hits):
    """Signed exchange response over the response on the second rail."""
    first, second = [arb(str(v), str(2*crossing.PAD)) for v in crossing.contrast(hits)]
    if not abs(first) > 0:
        raise ValueError("Unresolved first probe")
    return second/first


def compare(electric, neutral, faces):
    """The charged and neutral standards may have different local clocks."""
    if not electric > 0 or not neutral > 0:
        raise ValueError("Check sign and neutral geometry")
    forward = 3*electric*neutral
    rest = 3*electric/(1+forward**2).sqrt()
    rows = []
    for seen in faces:
        if not seen > 0:
            raise ValueError("Check the signed response")
        recovered = seen/(3*neutral)
        rows.append(dict(direction=seen, inferred=recovered,
                         rest=seen/(neutral*(1+seen**2).sqrt()),
                         relative=recovered/electric-1))
    return dict(contact=electric, direction=forward, rest=rest, comparisons=rows)


def interval(x):
    """Outward decimal grid, padded by one additional unit at each end."""
    if not isinstance(x, arb) or not x.is_finite():
        raise ValueError("Expected a finite ball")
    den = 10**10
    a = int((x.lower()*den).floor().unique_fmpz())-1
    b = int((x.upper()*den).ceil().unique_fmpz())+1
    if not arb(a)/den < x < arb(b)/den:
        raise ArithmeticError("Check rounding")
    return [a/den, b/den]


def run():
    data = survey.recover()
    prior = predict.run()
    later = observe.run()
    source = price_bound.SOURCE.read_bytes()
    receipt = json.loads(source)
    panel = transfer_scale.panel(True)
    if (receipt["manifest"] != prior["manifest"]
            or receipt["edges"] != [list(pair) for pair in panel[0].edges]):
        raise ValueError("Different release or holders")
    channels = {}
    for key, sign in (("even", 1), ("odd", -1)):
        rows = np.array(transfer_scale.readings(*panel, sign, periods=2))[:, ::2]
        np.testing.assert_allclose(rows, np.array(receipt[key]["live_rates"][:2])[:, ::2],
                                   rtol=0, atol=1e-13)
        channels[key] = rows
    result = {}
    with ctx.workprec(160):
        for i, home in enumerate(data.homes):
            pattern, _ = repeat.recover(data, i == 0)
            # Express every rate in units of the relay exchange.
            pattern = replace(pattern, rate=pattern.paths*data.arrival**2)
            lo, hi = limit.integral(pattern, 32)
            neutral = arb(str(lo-1e-9)).union(arb(str(hi+1e-9)))
            extra = later["homes"][home]["tests"][1:]
            counts = [prior["homes"][home]["counts"]]+[r["trial"]["imaginary"] for r in extra]
            faces = [orientation(hits) for hits in counts]
            result[home] = dict(neutral=neutral,
                                **{k: compare(ratio(row, 1e-5), neutral, faces)
                                   for k, row in channels.items()})
        return json.loads(json.dumps(dict(manifest=prior["manifest"], contacts=prior["contacts"],
                                          extract=prior["extract"], edges=receipt["edges"],
                                          native_sha256=sha256(source).hexdigest(),
                                          readings=result), default=interval, allow_nan=False))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False))
