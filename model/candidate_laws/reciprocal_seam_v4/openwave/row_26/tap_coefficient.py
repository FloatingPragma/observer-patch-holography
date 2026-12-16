"""Signed coefficient of the five-holder lower count by permutation paths."""

from collections import defaultdict
from itertools import combinations_with_replacement
import json

from flint import acb, arb, ctx


def histories():
    """Carry the positive turns as Gaussian integer numerators over 2^n."""
    live = {"2": (0, {(0, 1, 2, 3): (1, 0)})}
    for left in (0, 1, 0, 1):
        after = {}
        for path, (n, terms) in live.items():
            q = int(path[-1])
            ends = [q]
            for k in (left, left + 2):
                if q in (k, k + 1):
                    ends.append(2 * k + 1 - q)
                    continue
                i = k - int(q < k)
                out = defaultdict(lambda: [0, 0])
                for w, (x, y) in terms.items():
                    t = w[:i] + (w[i + 1], w[i]) + w[i + 2 :]
                    out[w][0] += x + y
                    out[w][1] += y - x
                    out[t][0] += x - y
                    out[t][1] += x + y
                n, terms = n + 1, out
            for j in ends:
                after[path + str(j)] = n, terms
        live = after
        yield live


def overlap(a, b):
    """Trace with Z^⊗4 divided by 16. Return real, imaginary, denominator."""
    n, u = a
    m, v = b
    re = im = 0
    for w, (x, y) in u.items():
        for t, (p, q) in v.items():
            perm = [w.index(j) for j in t]
            if any(j == k for j, k in enumerate(perm)):
                continue
            weight = 2 if perm[perm[0]] == 0 else 1
            re += weight * (x * p + y * q)
            im += weight * (x * q - y * p)
    return re, im, 8 * 2 ** (n + m)


def envelope(x):
    """Consecutive integer endpoints in units of 10^-18."""
    scale = 10**18
    a = int((x * scale).floor().unique_fmpz())
    assert a < x * scale < a + 1
    return [a, a + 1]


def swap_terms(live):
    """Insert each full swap on the ket side. Keep only nonzero overlaps."""
    answer = {}
    for r in range(4):
        for h, k in combinations_with_replacement(sorted(live), 2):
            n, terms = live[k]
            q = int(k[-1])
            if q in (r, r + 1):
                if int(h[-1]) != 2 * r + 1 - q:
                    continue
            else:
                if h[-1] != k[-1]:
                    continue
                i = r - int(q < r)
                terms = {
                    w[:i] + (w[i + 1], w[i]) + w[i + 2 :]: z for w, z in terms.items()
                }
            x, y, den = overlap(live[h], (n, terms))
            if x or y:
                assert (32 * x) % den == (32 * y) % den == 0
                answer[r, h, k] = (32 * x // den, 32 * y // den)
    return answer


def sign12(d, g):
    omega = (g**2 + (d / 2) ** 2).sqrt()
    sinc = omega.sin() / omega
    ubar = acb(omega.cos(), -d * sinc / 2)
    v = acb(0, g * sinc)
    p = (g * sinc) ** 2
    factor = p * (1 - p) / 16
    move = 2 * factor * (ubar * v).real
    colour = factor * (acb(1, -2) * acb(0, -d).exp() * ubar**2).real
    return dict(
        move=envelope(move), colour=envelope(colour), total=envelope(move + colour)
    )


def coefficient():
    nonzero = []
    sizes = []
    for live in histories():
        sizes.append(len(live))
        if len(sizes) <= 2:
            assert not swap_terms(live)
        if len(sizes) == 3:
            assert swap_terms(live) == {
                (0, "2222", "2332"): (2, -4),
                (0, "2223", "2333"): (2, -4),
                (1, "2223", "2333"): (1, -2),
                (1, "2211", "2332"): (2, 0),
            }
        for h, k in combinations_with_replacement(live, 2):
            if h[-1] != k[-1]:
                continue
            x, y, den = overlap(live[h], live[k])
            if x or y:
                assert y == 0 and 16 * x == den
                nonzero.append(sorted([h, k]))
    assert sorted(nonzero) == [["22111", "23321"], ["22112", "23322"]]
    with ctx.workprec(144):
        g = arb.pi() / 4
        omega = (g**2 + (arb(8) / 108) ** 2).sqrt()
        p = (g * omega.sin() / omega) ** 2
        k = (p * (1 - p)) ** 2 / 8
        return dict(
            layers=[[0, 2], [1, 3]] * 2,
            paths=sizes,
            parity_overlap_1_over_16=sorted(nonzero),
            times_k=[0, -1, 1, 0, 0],
            unit="1e-18",
            transfer=envelope(p),
            k=envelope(k),
            zero_detuning_k=[10**18 // 128] * 2,
            sign12=sign12(arb(16) / 108, g),
            reversed_sign12=sign12(-arb(16) / 108, g),
        )


if __name__ == "__main__":
    print(json.dumps(coefficient(), indent=2))
