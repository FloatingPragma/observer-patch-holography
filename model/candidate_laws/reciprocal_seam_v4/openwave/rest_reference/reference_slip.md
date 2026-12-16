# How much phase drift would change the mass test?

**The two fields have different tolerances.** A differential phase error of at most 10⁻⁷ radians per sweep leaves the [two-branch exclusion](branch_ratio.md) intact on both. A fixed phase offset cancels. If arbitrary offsets between pitches are allowed, a small additional drift is enough to restore mathematical compatibility. The data do not then identify a mass.

[Measured increments](branch_ratio.json) · [Exact implications in Lean](BranchRatio.lean) · [Rational bounds](test_ratio_bound.py) · [Independent two-write control](test_phase_anchor.py)

## 2a · A common reference for the two branches

Use the same prepared continuation of entry 1235. At each moving pitch the end comparison interferes that preparation with the one at π. On fresh copies compare the initial contrast with the contrast after two continuing writes. A fixed phase of the launch cancels from the ratio. The two signed changes have opposite signs. Denote their positive magnitudes by x,y at |q|=.03 and u,v at |q|=.06. Work on each side of π separately. A common shift in both signed changes adds a to x and subtracts it from y. Allow a different shift b at the other pitch. This models a reference error between the two terminal readings, or a proposed common term in the two effective branch energies.

Require the two branches to give the same squared momentum at each pitch in common energy units. Allow any nonnegative rest readings m and M. For increments X,Y this requires

    X²+2mX = Y²+2MY.

Consequently 2M = (r²−1)Y + 2mr with r=X/Y. For r>1, increasing Y forces r to fall. This argument allows an arbitrary momentum calibration shared at each pitch, even one with a different scale on the other side of π.

## The sharp tolerance on the nominal data

If |a| and |b| are at most e, the smallest cross-product difference is

    (u+b)(y−a) − (x+a)(v−b) ≥ uy−xv−e(x+y+u+v).

Put e*=(uy−xv)/(x+y+u+v). On these readings 2e* is smaller than each of x−y, u−v and v−y. Thus at or below e* the second ratio is at least the first, both exceed one and the second denominator is larger. Even equality of the ratios fails for any finite masses.

| Electric setting | First ratio | Second ratio | e* in radians per sweep, either direction |
|---|---:|---:|---:|
| −1 | 1.00015116 | 1.00027366 | (3.95, 3.97) × 10⁻⁷ |
| 0 | 1.00256668 | 1.00361335 | (1.933, 1.936) × 10⁻⁶ |

For e just above e*, take a=e and b=−e. The corrected ratios r,s now satisfy r>s>1. Both equations hold with

    m = [(s²−1)(v+e) − (r²−1)(y−e)] / [2(r−s)],
    M = mr + (r²−1)(y−e)/2.

The numerator stays positive by continuity. Both masses grow without bound as e decreases to e*. The threshold is an infimum on the printed increments. It is not an inferred physical mass or an estimate of instrument error. Extra constraints on mass, common offsets across the two fields, or independent error in the increments require a separate comparison.

## 1 → 2a · Could this be a free choice of phase for the whole sweep?

The registered encounters give a direct control. Start a lower at seat 2 and an upper at 6 on the eight-seat path with their electric writes. Ask for them at 4 and 5 after two writes. The sole contributing intermediate arrangement is 3 and 6. If p is the one-link probability of a lower hop, the answer has probability p²/4, about .062492 and .062425 on the two settings. No translated answer (4+2j,5+2j) with nonzero j is reachable in two writes, even on the repeated path.

A multiplier of unit modulus applied to the **whole** repeated sweep as a function of cell pitch convolves this sequence of amplitudes with its Fourier coefficients. Since there is exactly one nonzero amplitude, every nonconstant multiplier (up to equality almost everywhere) violates the two-write range. The control exp(−i cos K / 2) predicts a rate above .00366 at the forbidden 6,7. With matched preparation, errors below .0018 on each rate distinguish the two predictions. A constant multiplier preserves all the zeros.

This locality argument concerns all translated outputs on the specified continuation. It still allows an effective term acting only on the selected modes, a detector with a drifting reference or a different continuation. A second test of those alternatives must retain the relative phase between pitches. The splitting of the branches at one pitch cancels the very term at issue.
