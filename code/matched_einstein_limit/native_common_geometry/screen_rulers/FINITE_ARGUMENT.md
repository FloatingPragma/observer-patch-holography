# Finite implications used by the material-screen experiment

These arguments concern the declared native material instruments. They install no proper metric and prove no unstated gravitational identification.

## Exact spectator null for the pairing intervention

Work in either retained reversal sector. Let the register be `mobile ⊗ left ⊗ right`. The zero-contrast integer generator is checked entry by entry to have the form

```
2H = A_mobile,left ⊗ I_right.
```

In canonical right-bit order, both off-diagonal right blocks vanish and the two diagonal blocks agree. This finite block check proves the factorization, including the parity-one term of the native law. Every orbital target projector is `P_mobile ⊗ I_left ⊗ I_right`. Thus the propagator, miss projector, first-arrival Kraus operators, sequential return Kraus operators and their outcome effects all factor as `operator_mobile,left ⊗ I_right`. This closure follows from addition, multiplication, adjoints and the finite-dimensional exponential power series. The first-arrival renewal recursion used in the code is equivalent to the product of these propagation and miss operators.

Let `X_b` be the unnormalized two-head block in sector `b`, let `L_b=Tr_right X_b`, and let `R` be the normalized global right marginal. The independent-partner stock is `Y_b=L_b ⊗ R`, hence `Tr_right Y_b=L_b`. An outcome effect after the same orbital launch has form `E_b ⊗ I_right`. Consequently

```
Σ_b Tr[(E_b ⊗ I_right) X_b]
  = Σ_b Tr[E_b L_b]
  = Σ_b Tr[(E_b ⊗ I_right) Y_b].
```

The equality applies to every outcome, time, timeout and score, without assuming anything about the inaccessible microstate. It also holds for any unknown physical source whose conditional left marginal is preserved by the intervention. The receipt checks both the exact native generator blocks and the center's partial-marginal equality; the tiny numerical probability residual is bounded separately.

At contrast eight the right blocks do not have this factorization. The measured vacancy ranging contrasts then show that the specific native output instrument distinguishes the original source and its independent-partner replacement. Because their relevant one-head marginals agree, these are operational records of the retained correlation. No conclusion that all such correlations are gravitational, or that they equal one unique modular observable, follows from this argument.

## Three measured baselines define one triangle decoder

For the three reciprocal squared-range summaries `a=d01²`, `b=d02²`, `c=d12²`, put

```
G = [[a, (a+b-c)/2], [(a+b-c)/2, b]].
```

The interval calculation proves `a>0` and `det G>0`. Thus there exists a nondegenerate Euclidean triangle with those three lengths. Its area is `sqrt(det G)/2` and its included-angle cosine is `(a+b-c)/(2 sqrt(ab))`. These are observer-comparable functions of the three measured baselines. They do not prove that a material screen is a proper Euclidean triangle in spacetime.

For the independently supplied two-dimensional control coordinates `z_ij`, the three equations `dij²=z_ijᵀ M z_ij` have an exact rational inverse. Positivity of the inferred symmetric matrix is checked with intervals. Every held pair then has a prediction with no remaining fit coefficient. Disjoint held intervals reject this particular affine-ruler assignment. The source-dependent metrics need not be identical for this rejection: the test grants each panel its own positive matrix.

## A bearing-independent five-point correction floor

Let `S` be the five-by-five reciprocal squared-range matrix, with zero diagonal. Let `P=I-11ᵀ/5` and `B=-PSP/2`. Every realized capped mean score lies between one-half and three, so all reciprocal lengths are at most three.

The reference matrix `S0` with off-diagonal entries nine gives `-PS0P/2=(9/2)P`. Let

```
e = max_i Σ_{j≠i} |Sij-9|,
g = 9/2 - e/2.
```

Because `S-S0` is symmetric, its spectral norm is at most its maximum absolute row sum. On the four-dimensional centered subspace,

```
B ≥ g I.
```

The full count/native/source intervals give `g>4.109` for every tested panel. This bound uses no two-dimensional bearing coordinates.

For any exact flat two-dimensional configuration with squared-distance matrix `S'`, its centered Gram `B'` has rank at most two. A unit vector in the centered kernel of `B'` therefore satisfies `||B-B'||≥g`. If every squared distance changes by at most `ε`, the symmetric off-diagonal row bound gives `||B-B'||≤(5-1)ε/2=2ε`. Consequently at least one squared distance changes by `g/2` or more.

If all original lengths are at most three and every length changes by at most `δ`, then every squared length changes by at most `δ(6+δ)`. Hence

```
δ ≥ sqrt(9+g/2) - 3.
```

This gives the deposited lower bounds greater than 0.3248. It excludes an exact flat two-dimensional interpretation at the declared clock rates. It does not bound an arbitrary curved surface, prove that the native microscopic pixels must be a weakly curved proper screen, or identify a continuum refinement.

## Complete records and uncertainty

Each directed outcome variable has scores between one-half and three. Hoeffding's inequality and a union bound across all `M=480` independent count panels give simultaneous confidence at least `1-α` with

```
|sample mean - source-center mean|
  ≤ (5/2) sqrt(log(2M/α)/(2N)),
α=0.01, N=2^44.
```

The archived normalized source target is enclosed by Hilbert–Schmidt radius `2e-7` on its eight-dimensional algebra. The code uses the conservative trace bound `sqrt(8)*2.01e-7`; the score effect has operator norm at most three. Ordinary dephasing is a channel and does not enlarge trace distance. Replacing by the product of marginals enlarges the trace norm by at most two, by adding and subtracting one intermediate product and using trace-norm contractivity of partial trace. These bounds give separate source allowances for each stock. A comparison of two mean intervals retains both allowances, so it remains valid without assuming independent source-calibration errors.

The native kernel errors propagate through every first-arrival renewal term and every completed-return product. The timeout is the full positive complement of the returned effects. No missing branch is set to zero or discarded. A further `1e-13` allowance covers deposited binary64 conversion and small-matrix pairing. The interval decoder uses exact rational bearing coefficients and count centers, with outward binary64 endpoints only when writing the receipt.

Every conclusion above is about measured material timing, correlation visibility or the stated ruler candidate. A finite Einstein implication would additionally need the same actual records to discharge its normalized proper-region source and area premises. That further map is not asserted here.
