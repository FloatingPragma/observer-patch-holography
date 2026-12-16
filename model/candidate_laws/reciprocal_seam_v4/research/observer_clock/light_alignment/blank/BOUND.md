# How much can the excited field lower the price?

[Observer comparison](README.md) · [Calculation](spectrum.py) ·
[Scalar checks](Blank.lean) · [Independent star test](test_blank.py)

Use the [full mobile form](../mobile/FIELD.md) with the
principal frequencies and the same continuous action.
Subtract B and first drop the nonnegative static residual.
Assume flat label transport, so that one local choice of
frame at each holder makes every internal transport the
identity. A curved transport can change the upper trial.
No internal spin conclusion uses this assumption.

## Separate all displaced vacua from the rest

At each holder use the common vacuum coordinates of the
mobile form. Let P collect the local field vacua, Q = I−P,
N the sum of the oscillator prices θₘ times their occupation
numbers and H the sum of N and the nonnegative hopping
form. The frequency check gives θₘ ≥ 1/20. A hop along e
writes a real displacement αₑ. Reversal changes its sign.
Set vₑ = exp(−‖αₑ‖²/2). On the vacuum subspace A = PHP has
diagonal g times the active degree and entries −g vₑ on
neighbouring holders. Here g = π/4.

For t = .0228 the Q block exceeds t. Complete the square
in Q using just N there. It suffices to show

    A − tI − PHQ (N|Q − tI)⁻¹ QHP ≥ 0.

Indeed the excited quadratic form of H dominates that of
N, and minimizing the latter plus the cross term gives
the displayed negative correction. The inverse is bounded.
The cross term from the vacuum has finite norm because
the hopping operator is bounded. The argument applies on
the oscillator form domain.

## Which pairs of writes can interfere?

Group writes by their receiving holder i. For every
ordered pair of incoming links e from j and f from k,
take their signs toward i. Include j = k. In the symmetric
tensor representation the m-quantum component of the
incoming coherent state is vₑ αₑ^⊗m / √(m!). Its matrix
element against the other incoming state contributes to
the correction at j,k. No interference connects distinct
receiving holders in the inverse used above.

Let z = αₑ · α_f. Write

    K(s) = Σₗ αₑₗ α_fₗ / (θₗ−s).

For m = 1 the contribution is g² vₑ v_f K(t). For
m ≥ 2 the positive tensor denominator obeys

    1/(Σₐ θₐ − t) ≤ Σₐ 1/(θₐ − t/m) / m²
                   ≤ Σₐ 1/(θₐ − t/2) / m².

Apply Cauchy to the m positive numbers θₐ−t/m for the
first inequality. Both inequalities hold diagonally on
the tensor basis before contraction with the incoming
columns. They therefore give a quadratic form bound
even for negative off-diagonal entries. Summing through
m = 6 gives the upper correction D with contributions

    g² vₑ v_f [K(t) + K(t/2) Σ_{m=2}^6 z^(m−1)/(m! m)].

For the remaining occupations put r = max ‖αₑ‖². The
positive tail at one receiving holder has norm at most
its trace. Each of at most three incoming columns
contributes at most g² exp(r) r⁷ / (7! (7 min θ−t)).
Each input participates at most three times. Thus the
omitted operator is bounded above by nine times that
last expression times identity, less than 4 × 10⁻¹²
in the replay. The calculation keeps all 1677 positive
field directions on each write.

## How is the sign checked?

Factor A−D−(t+10⁻⁵)I sparsely, using the same row and
column order. Form a candidate square root X from the
unit lower factor and the square roots of the pivots,
then undo the permutation. Round X to multiples of 10⁻⁸
and the target matrix to multiples of 10⁻¹⁶. Multiply
the rounded factors in integers. Every partial dot
product fits in a signed word by Cauchy and the checked
row norms. Add back the row error of rounding the target.
The maximum absolute row sum of the symmetric remainder
is below 1.4 × 10⁻⁶ in this replay. Together with the
tail this uses less than the 10⁻⁵ margin. This proves
the lower comparison given the numerical inputs.

For an upper trial take the normalized lowest numerical
vector of A and the vacuum at every holder. Only its
Rayleigh quotient matters. The trial mean before the
static residual is .0272524801 to ten decimal places.
Include w in the upper bound. The mean is an upper
bound on the minimum and controls the switch probability.
No identification of a particular eigenvector of H
is required.

The static field bounds use integer witnesses. The field
axes, contractions, trial and floating inputs to the square
check use ordinary numerical arithmetic. Their rounding
errors are outside these bounds. These results control
the infinite occupation tail and the specified instrument
errors. They are numerical estimates. The independent
test constructs the displacement by a matrix exponential
on a three-link star, checks both Schur comparisons and
retains a reversed link.
