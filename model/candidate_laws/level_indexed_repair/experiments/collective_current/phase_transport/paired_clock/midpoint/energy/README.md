# Could B’s last dispatch occur before halfway?

**A conditional answer at any Hilbert dimension.** If an autonomous quantum predictor for B’s recorded operations has independently bounded mean energy E above ground and the duration of B’s receipt gap is Δ, then EΔ/h ≤ 2 would put the last issue strictly after halfway. Neither E nor Δ is measured here. This is a finite condition on a proposed description of B’s records.

## Four distinguishable answers in B’s book

On [the returning trains](../../CIRCUIT.md), bounded Level 202, mask 28, orientation 1 with decreasing priority, B is 65155. The [reader](check.py) checks the C–B registration. Entry 51 is receipt 27 on slot 2. The following three entries pay doors 2, 0 and 1. Entry 55 is receipt 28. Thus the first four entries here have four distinct answers to the same local question about the operation, including its direction and slot.

Suppose a time-independent Hamiltonian bounded below evolves the predictor freely. A common measurement on a fresh copy at each queried date must predict the answer with certainty. No feedback, additional inputs or index to the detector are allowed. The four states must then have mutually orthogonal supports. E includes the entire autonomous mechanism. These are hypotheses of the comparison. The payments themselves need no common background time.

Write τ for the duration assigned by B from 51 through 54 and let a,b,c be the three positive gaps divided by τ. They sum to one. Let X denote energy above the lower bound times τ/h in the prepared spectral measure. Orthogonality makes the expectation of exp(2πisX) vanish at each of the six separations

    a, c, b, 1−a, 1−c, 1.

For mixed preparations, every vector in the initial support evolves into the corresponding orthogonal supports. The same spectral expectation follows by linearity. We prove Eτ/h > 1. Thus τ > Δ/2 whenever EΔ/h ≤ 2.

## Short gaps

For u ≥ 0,

    u + sin u ≥ (π/2)(1−cos u).

On [0,2π] the derivative of the difference is 2 cos(u/2)[cos(u/2)−(π/2) sin(u/2)]. The interior minimum at π has value zero, as does the left endpoint. Further periods only increase the difference. Take expectations with u=2πsX. The result is s Eτ/h ≥ 1/4. Any gap s below 1/4 therefore suffices.

## Three gaps at least one quarter each

For any x ≥ 0 form

    W = x + Σ [u_s cos(2πsx) + v_s sin(2πsx)] / 100.

Keep each occurrence of a separation, even when two coincide. In the order shown above the six coefficient pairs are (22,23), (22,23), (10,37), (17,10), (17,10), (20,3). Their absolute sum after division by 100 is 2.14. At x ≥ 13/4, W ≥ x−2.14 > 1. On the remaining compact domain the following finite bounds prove W > 1. Consequently its expectation Eτ/h is strictly above one. The coefficients were selected by numerical search. The proof uses only rational inequalities.

* **Grid.** Use the triangular lattice in (a,c) with mesh 1/64 on a,c ≥ 1/4, a+c ≤ 3/4, and x from 0 to 13/4 with mesh 1/32. The code uses symmetry in a and c. Every grid value exceeds 1.056. Reduce each angle to one quadrant, approximate π by 355/113 and truncate sine and cosine at degree 12. The alternating arctangent identity in the code bounds the angle error by 0.5×10⁻⁶. Taylor error is below 10⁻⁶ and conversion to integer units of 10⁻⁷ adds at most 10⁻⁷. The check subtracts 2×10⁻⁶ per unit coefficient.
* **Interpolation.** Split grid squares along the line of constant a+c. Every separation s is affine and varies by at most 1/64 across such a triangle. Its value at a point is the barycentric average of its vertex values. Interpolating a twice differentiable function at an average incurs at most the second-derivative bound times the squared range divided by eight, by Taylor’s formula and the range bound on variance. For sine or cosine use (2πx)² in s, then (2πs)² in x. The total error is at most

      5 × 2.14 × [(13/(4×64))² + (1/32)²] < 0.039,

  since (2π)² < 40. This certifies every admissible triple and energy.

Run `python -IBS check.py` with Python 3.11 or later. The operation labels make this a stronger predictor than the [receipt-only comparison](../../return_phase/ENERGY.md). The bound does not convert payments into elapsed time or identify an observed body’s energy.
