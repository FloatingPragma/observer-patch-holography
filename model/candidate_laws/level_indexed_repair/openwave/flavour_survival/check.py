"""Recover a held appearance prediction; audit the native three-outcome rank reader."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import runpy

from sympy import I, Matrix, Rational as Q, conjugate, eye, im, re, simplify, sqrt

HERE = Path(__file__).resolve().parent
PAIRS = tuple(combinations(range(3), 2))


def phase(z):
    return tuple(simplify(value) for value in (1, z, z**3))


def transition(U, h, alpha, beta):
    amp = sum(U[beta, i]*conjugate(U[alpha, i])*h[i] for i in range(3))
    return simplify(amp*conjugate(amp))


def infer_weights(samples, probabilities):
    # 1 - P_aa = 2 Σ (1 - Re[h_i conj(h_j)]) p_ai p_aj.
    design = Matrix([[2*(1-re(h[i]*conjugate(h[j]))) for i, j in PAIRS] for h in samples])
    assert design.det() != 0
    ab, ac, bc = design.inv()*Matrix([1-p for p in probabilities])
    assert min(ab, ac, bc) > 0
    weights = [sqrt(ab*ac/bc), sqrt(ab*bc/ac), sqrt(ac*bc/ab)]
    assert sum(weights) == 1
    return weights


def survival(weights, h):
    amp = sum(w*z for w, z in zip(weights, h))
    return simplify(amp*conjugate(amp))


def discriminant(e, m):
    a, b, c = [x*y for x, y in zip(e, m)]
    return 4*a*b - (c-a-b)**2


def held_predictions(e, m, h):
    tau = [1-x-y for x, y in zip(e, m)]
    assert min(tau) >= 0 and sum(tau) == 1
    ee, mm, tt = (survival(row, h) for row in (e, m, tau))
    mean = (1-ee-mm+tt)/2
    disc = discriminant(e, m)
    assert disc >= 0
    j = sqrt(disc)/2
    def sine(i, k):
        return -im(h[i]*conjugate(h[k]))
    odd = 2*j*(sine(0, 1)+sine(1, 2)-sine(0, 2))
    return mean, (simplify(mean+odd), simplify(mean-odd))


def calibrated_example():
    # Exact synthetic validation; the decoder below sees only six survival numbers.
    s, c, r, t, h, k = Q(3,5), Q(4,5), Q(5,13), Q(12,13), Q(8,17), Q(15,17)
    U = Matrix([[c*t, s*t, -I*r],
                [-s*k-I*c*h*r, c*k-I*s*h*r, h*t],
                [s*h-I*c*k*r, -c*h-I*s*k*r, k*t]])
    assert simplify(U*U.H) == eye(3)
    samples = [phase(z) for z in (I, (3+4*I)/5, (5+12*I)/13)]
    e, m = (infer_weights(samples, [transition(U, x, a, a) for x in samples]) for a in (0, 1))
    assert [e[2], e[1]/(1-e[2]), m[2]/(1-e[2])] == [r**2, s**2, h**2]
    branch = None
    for z in ((-7+24*I)/25, (-3+4*I)/5):
        clock = phase(z)
        mean, alternatives = held_predictions(e, m, clock)
        direct, reversed = (transition(U, clock, a, b) for a,b in ((0,1),(1,0)))
        assert mean == (direct+reversed)/2 and direct != reversed
        assert set(alternatives) == {direct, reversed}
        if branch is None:
            branch = alternatives.index(direct)
        else:
            assert alternatives[branch] == direct
    # Two admissible individual survival spectra with strictly positive remaining
    # column weights can still fail the common-unitary test.
    invalid = discriminant([Q(8,10),Q(1,10),Q(1,10)],[Q(19,100),Q(80,100),Q(1,100)])
    assert invalid < 0
    return mean, direct, reversed, invalid


def handedness_control():
    omega = (-1+I*sqrt(3))/2
    F = Matrix(3,3,lambda a,b: omega**(a*b)/sqrt(3))
    assert simplify(F*F.H) == eye(3)
    h = (1, conjugate(omega), omega)
    for matrix in (F, F.conjugate()):
        assert all(transition(matrix,h,i,i) == 0 for i in range(3))
    assert [transition(matrix,h,0,1) for matrix in (F,F.conjugate())] == [1,0]


def native_detector():
    reader = HERE.parents[1] / "experiments/particle_identification/families/capture_clock/check.py"
    r = runpy.run_path(str(reader))
    data = r["load"](reader.with_name("books.json.gz"))
    receiver, signal = data["receiver"], data["signals"][0][-2]
    counts = Counter()
    for key, episode in data["rows"].items():
        priority, _, _, name = key.split("/")
        if name not in ("0", "2", "4"):
            continue
        for timing in ("long","short"):
            paired = r["pages"](episode["queries"][timing],data["rosters"][int(priority)])
            received = r["arrivals"](paired,receiver)
            assert received.count(signal) == 1
            counts[timing,int(name),received.index(signal)+1] += 1
    results = []
    for timing, ranks in (("long",(2,1,3)),("short",(3,1,3))):
        for offset, rank in zip((0,2,4),ranks):
            assert counts[timing,offset,rank] == 8
        results.append(Matrix(3,3,lambda row,col: int(ranks[col] == row+1)))
    assert sum(counts.values()) == 48
    long, short = results
    hidden = Matrix([1,0,-1])
    assert long.rank() == 3 and short.rank() == 2 and short*hidden == Matrix.zeros(3,1)
    assert long*hidden != Matrix.zeros(3,1)


if __name__ == "__main__":
    mean, direct, reversed, invalid = calibrated_example()
    handedness_control()
    native_detector()
    print(f"Held synthetic appearance: mean {float(mean):.6f}, "
          f"forward {float(direct):.6f}, reverse {float(reversed):.6f}.")
    print(f"Unphysical pair of weight rows: discriminant {invalid}. "
          "The Fourier controls return 1 and 0. Native timing matrices have ranks 3 and 2.")
