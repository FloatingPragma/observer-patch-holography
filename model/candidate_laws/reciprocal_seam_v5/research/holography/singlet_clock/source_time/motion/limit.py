"""Linear response from two additional preparations per line, without differencing kicks."""

import numpy as np

from . import audit, reader


def spreads(moments, n, seats):
    p, q = np.array(moments)/n
    e = reader.allowance(n)
    lo = q-e-(p+e)**2
    hi = q+e-np.maximum(0., p-e)**2
    if np.any(lo <= 0):
        raise ValueError("Unresolved midpoint variance")
    sigma = (seats-1)*np.sqrt([lo, hi])
    return sigma.mean(axis=0), (sigma[1]-sigma[0])/2+1e-10


def decode(data, limit, seats):
    scan = data["scan"]
    result = reader.resolve(scan["calibration"], scan["reference"],
                            limit[data["word"]], data["n"])
    sigma, ds = spreads(limit["moments"], data["n"], seats)
    return result, sigma, ds


def slopes(decoded, seats, first, last):
    result, sigma, ds = decoded
    value, radius = result.window(first, last)
    rates, bounds = audit.velocity(value, radius, seats)
    shape = (3, 2, 2, 2)  # field, input, ±i, mark
    plus, minus = np.moveaxis(rates.reshape(shape), 2, 0)
    err = bounds.reshape(shape).sum(axis=2)
    chi = (plus-minus)*sigma[:, None]
    width = err*(sigma+ds)[:, None]+abs(plus-minus)*ds[:, None]
    return chi, width+1e-10


if __name__ == "__main__":
    for level, (l, h) in audit.WINDOWS.items():
        key = audit.read(level, "audit")
        seats = len(key["tree"]["path"]["homes"])
        for word in ("01", "0001011"):
            fit = decode(audit.read(level, word), audit.read(level, "limit"), seats)
            chi, err = slopes(fit, seats, l, h)
            for i, field in enumerate(key["fields"]):
                print(level, word, field, "response", chi[i].ravel().round(6),
                      "radius", err[i].ravel().round(6))
