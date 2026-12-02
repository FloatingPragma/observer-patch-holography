"""The release-clock multinomial with a specified binary64 BTPE centre.

The BTPE proposal geometry follows NumPy v2.3.5 random/src/distributions/distributions.c.
The rare ambiguous centre uses one rounded (n+1)*r and an exact binomial mass-ratio test.

Copyright (c) 2005-2017, NumPy Developers. All rights reserved.
Redistribution and use in source and binary forms, with or without modification,
are permitted provided that the following conditions are met:
* Redistributions of source code must retain the above copyright notice, this
  list of conditions and the following disclaimer.
* Redistributions in binary form must reproduce the above copyright notice,
  this list of conditions and the following disclaimer in the documentation
  and/or other materials provided with the distribution.
* Neither the name of the NumPy Developers nor the names of any contributors
  may be used to endorse or promote products derived from this software without
  specific prior written permission.
THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON
ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
"""

from fractions import Fraction
from math import comb, floor, log, sqrt
from operator import index

import numpy as np


def _binomial(rng, n, p):
    r = min(p, 1-p)
    centre = (n+1)*r  # One rounding; n+1 is exactly representable at these shot counts.
    m = floor(centre)
    if n*r <= 30 or m == floor(n*r + r):
        return rng.binomial(n, p)
    q = 1-r
    halfwidth = floor(2.195*sqrt(n*r*q) - 4.6*q) + 0.5
    left, right = m+0.5-halfwidth, m+0.5+halfwidth
    height = 0.134 + 20.5/(15.3+m)
    a = (centre-left)/(centre-left*r)
    b = (right-centre)/(right*q)
    left_rate, right_rate = a*(1+a/2), b*(1+b/2)
    shoulder = halfwidth*(1+2*height)
    tail = shoulder + height/left_rate
    area = tail + height/right_rate
    odds = Fraction(r)/(1-Fraction(r))
    while True:
        u, v = rng.random()*area, rng.random()
        if u <= halfwidth:
            y = floor(m+0.5-halfwidth*v+u)
            break
        if u <= shoulder:
            x = left + (u-halfwidth)/height
            v = v*height + 1 - abs(m-x+0.5)/halfwidth
            if v > 1:
                continue
            y = floor(x)
        elif v == 0:
            continue
        elif u <= tail:
            y = floor(left + log(v)/left_rate)
            v *= (u-shoulder)*left_rate
        else:
            y = floor(right - log(v)/right_rate)
            v *= (u-tail)*right_rate
        if 0 <= y <= n and v <= Fraction(comb(n,y), comb(n,m))*odds**(y-m):
            break
    return n-y if p > 0.5 else y


def multinomial(rng, shots, probabilities):
    """Draw the clock's nine-outcome, eighth-grid probabilities in archive order."""
    shots = index(shots)
    if not 0 <= shots <= 1024:
        raise ValueError("Clock panels admit zero to 1024 repetitions")
    probabilities = np.asarray(probabilities, dtype=float)
    if (probabilities.shape != (9,) or not np.isfinite(probabilities).all()
            or np.any(probabilities < 0) or np.any(probabilities > 1)
            or not np.array_equal(8 * probabilities, np.floor(8 * probabilities))
            or probabilities.sum() != 1):
        raise ValueError("Expected nine normalized clock probabilities in eighths")
    return ordered_counts(rng, shots, probabilities)


def ordered_counts(rng, shots, probabilities):
    """Successive binary64 conditional binomials for a finite pointer panel."""
    shots = index(shots)
    probabilities = np.asarray(probabilities, dtype=float)
    if (not 0 <= shots <= 4096 or probabilities.shape not in ((4,), (9,))
            or not np.isfinite(probabilities).all() or np.any(probabilities < 0)
            or np.any(probabilities > 1)
            or abs(sum(map(float, probabilities)) - 1) > 8*np.finfo(float).eps):
        raise ValueError("Invalid pointer count or incomplete probability vector")
    counts = np.zeros(len(probabilities), dtype=np.int64)
    remaining = 1.0
    for j, probability in enumerate(probabilities[:-1]):
        if shots == 0:
            break
        counts[j] = _binomial(rng, shots, float(probability)/remaining)
        shots -= int(counts[j])
        remaining -= float(probability)
    counts[-1] = shots
    return counts
