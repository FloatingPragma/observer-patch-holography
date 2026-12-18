# A free clock with the source phase

[Registration](PLAN.md) · [Line measurement](period.py) · [Terminal counts](period.json) · [Population test](population.py) · [Helper counts](population.json) · [Certificates](test_period.py)

**4 · A persistent line.** Start one neutral at D and let all seven
enrolled contacts run in their own priority. The eight receivers
see a component of their occupation probabilities that repeats
every four complete lists. Appending the two source exposures
advances this line by exactly one list. A negative in the
balanced positive background gives the same readings. Changing
that background's electric preparation reduces the measured
component at every seat.

**5 · Does the source share its thermal time?** On the same
two modes, one of three balanced deliveries has the population
ratio 1/2 required by the [source clock](THERMAL.md). The centre
and the other delivery give **3/2**. The centre has the opposite
ordering of populations to that of a positive-temperature
reference with the proposed positive gap. An exact common
phase advance is insufficient to identify a common thermometer.

## One signal on the enrolled tree

Use the [Level 202 homes, manifest and preparations](PLAN.md).
The [stock transfers](../../scatter/path.py) clear the two
positive singles from U and T. Keep the primary neutral at D.
The negative preparation instead supplies a single 5 at D
surrounded by seven identical 1s. The [electric readings](INTERVAL.md)
give a common price over positions in either case. The third
preparation starts every outward link at −1 instead of −2 for
the negative. All subsequent records are fresh controlled
continuations. The probability denominators start at a prepared
opening. Stock and source encoding costs are separate.

In order DB, BA, AC, CX, XZ, CU, UT the [enrollment](../../ports/channel.py)
gives ranks 28, 27, 31, 19, 20, 3, 1. The repeated [free
release](../../../../../../SPEC.md#release-and-detection) therefore has
the successive matchings

    UT and BA,     CU and DB,     CX,     XZ and AC.

Each observer retains its own continuing records, including waits.
After four more such records the same position in the list comes
round. Start at the opening, count complete lists n and read the
tracer at the selected stop. On separate copies run DB with AC
and then XZ with UT at that stop before reading. No one measures
the route in between. The two added matchings are the source
banks. Four release records label a return of the apparatus.
They supply no duration in seconds.

## Why the quarter turn survives

With an equal price, remove its common phase. A gate on a pair
leaves equal amplitudes alone and multiplies their difference by
−i. In the order D, B, A, C, X, Z, U, T use the two columns

    s = (1, 1, 1, 1, 1, 1, 1, 1) / √8,
    v = (1,−1,−1, 1, 1,−1, i,−i) / √8.

Both one full release list and the combined source banks send
(s,v) to (s,−iv). In the list UT first turns (i,−i) to (1,−1).
CU then sees equal amplitudes, as do BA and CX. Each of the four
opposite pairs gets one quarter turn. In the banks those pairs
are the only contacts.

**A sufficient condition on a tree.** For any equal-price single
tracer on a tree with a perfect matching, and any order using each
edge once, there is a mode of this kind. Require opposite initial
amplitudes on the matched pairs. At each unmatched contact, require
equality *at that visit*. This fixes a ratio of the two initial
amplitudes, because each end has acquired −i if and only if its
own matching edge has passed. These edge ratios determine unit
moduli consistently by propagation from a root, since there is
no cycle. The resulting mode is orthogonal to the constant mode.
Every matching edge advances its two ends once. This proves the
claim without sorting a general spectrum. Additional lines at
the same frequency could obscure the signal on a different tree.

**Which line does D excite?** Write U for the list with common
phase removed and p for its characteristic polynomial. The
[exact Gaussian rational check](test_period.py) gives

    gcd(p(x), p′(x)) = 1,      gcd(p(x), p(−ix)) = x−1.

Thus the only ordered eigenvalue pair with ratio −i is the pair
above. For a sharp D start let Pⱼ(n) be the probability at j
after n lists. In the expansion of Pⱼ as products of amplitudes
and their conjugates, averaging iⁿ Pⱼ(n) retains just that pair.
The limit is √8 vⱼ/64. Indeed both initial overlaps are 1/√8.
Appending the source banks multiplies the coefficient by −i,
since it advances the two selected columns accordingly. Other
frequencies remain in the raw occupations. There is no claim
that every probability repeats after four lists.

## Can several lists implement one whole report?

**No fixed encoding of the three launch alternatives works on
this eight-seat single-tracer space.** This statement concerns
the complete coherent action at exact list boundaries. One
report has two independent active columns turning by −i relative
to the blank. One list has only one such ordered pair. The
obstruction survives every positive integer number of complete
lists, even with a different contact priority on the same tree
held fixed from list to list.

For the count argument, form the resultant of p(x) and p(xy)
in x. Its roots are all ordered eigenvalue ratios y. Multiply by
its coefficient conjugate and factor over the rationals. The
[exact calculation](test_period.py) gives the cyclotomic part
(y−1)^16 (y²+1)^2 of this degree 128 polynomial. A ratio with
a positive integer power equal to −i must be a root of unity.
Only i and −i can do this here. Each occurs once in the
unmultiplied resultant by the simple spectrum and gcd above.
At any fixed power at most one contributes. The two independent
active to blank transitions are therefore impossible. The same
argument excludes two independent observable coherences with
this exact frequency under that power of the list.

For priority independence, let D have as columns the seven edge
differences in visit order. Write DᵀD = 2I+L+Lᵀ with L strictly
lower triangular and put a = (1+i)/2. At visit j the vector loses
a times column j times the incoming difference at j. Collecting
these seven differences gives (I+aL)⁻¹Dᵀ applied to the start.
Consequently U = I−aD(I+aL)⁻¹Dᵀ. The determinant identity
det(I+AB) = det(I+BA) gives

    p(x) = (x−1) det[(x−1+2a)I + a(xL+Lᵀ)].

Two different columns have nonzero inner product just when
their edges meet. The graph of these incidences consists of
one triangle at C with paths attached. In the determinant
expansion a transposition contributes the same product a²x
for either order. The two orientations of the triangle together
give a³(x+x²), since the three incidence signs multiply to one.
All other factors are diagonal. The polynomial is independent
of the visit order, although the visible phases can change.

This leaves approximate returns, additional degrees of freedom,
an intervening measurement or a different number of visits to
individual links outside the exclusion. In particular, applying
the two banks separately remains a valid controlled experiment.

## Two finite windows

Take n = n₀ plus the sum of four independent uniform integers
from 0 to 127. Use n₀ = 0 and 1,024. The four residues are
equiprobable. Sample each residue separately. At j combine its
four frequencies as (p₀−p₂+i(p₁−p₃))/4. No fit to a time series
or measured phase enters this choice. The hypothesis came from
the release operator.

For both equal-price preparations, the [integer calculation](test_period.py)
bounds the difference between each finite mean and the isolated
line by 0.000011, also after both banks. It propagates Gaussian
integer amplitudes with denominator 2^(7n), convolves the four
uniform weights and compares squared errors exactly. For 2³²
independent virtual trials per residue, each terminal probability
has error at most ε = √(32/(2 × 2³²)) + 10⁻⁹. On the combined
coefficient this gives ε/√2. Including the window error gives
less than **0.00006** per seat. All seats pass on both windows.
With the changed field the modulus at all seats is below 0.003
on both measured windows, against 1/64 in the equal-price limit.
This control concerns a particular line and two windows. Other
frequencies or later recurrences remain possible.

## A thermometer on the two modes

Use the [three balanced 54-visit deliveries](../../scatter/RADII.md)
of the two active answers and the blank. At input their respective
weights are 1/4, 1/4 and 1/2. Keep the launch labels hidden. Measure
immediately after delivery and on independent copies 64 complete
lists later. One set of copies gives all eight occupations pᵢ.
For each pair i,j pick a third seat k. Record a failure if it
is occupied. Otherwise take a quarter exchange on ik and then
jk, and ask whether k is occupied. Separately reverse their order.
Full swaps on the unique paths implement the addressed exchanges.
Normalize each result over all attempts, including the initially
occupied helper.

Write a and b for the two helper hit probabilities. With incoming
amplitudes x and y the final k amplitude on the empty branch is
[x+(1+i)y]/2 in the first order. Expanding both squared moduli
and averaging over the preparation therefore gives

    Re ρᵢⱼ = a+b−3(pᵢ+pⱼ)/4,     Im ρᵢⱼ = a−b+(pᵢ−pⱼ)/4.

The first input reaches the helper with squared coefficient 1/4
and the second with 1/2. Their difference must be removed from
the imaginary comparison. It cancels in the turning population
because the entries of v sum to zero. It can change a cross
term between the two modes.

Here ρ collects the measured comparisons in this phase convention.
A common rephasing of its basis and the mode vectors changes
neither weight. Form pₛ = s†ρs and pᵥ = v†ρv. Their ratio on
this two-mode reader has the following bounds across both stops
and both tracers.

| Delivery | Uniform mode pₛ | Turning mode pᵥ | Observed pᵥ/pₛ |
|---|---:|---:|---:|
| Centre | 1/8 | 3/16 | [1.4925, 1.5076] |
| Plus | 1/8 | 3/16 | [1.4925, 1.5076] |
| Minus | 1/8 | 1/16 | [0.4955, 0.5046] |

The two middle columns are predictions. The uniform overlap of
the blank is 1/2. The active columns have zero uniform overlap.
The squared overlaps of the two active columns with v sum to
3/4, 3/4 and 1/4 respectively by the [balanced routes](../../scatter/radii.py).
The blank has zero turning overlap. Both weights are preserved by
any whole number of lists. So is their ratio conditional on being
in this pair of modes. The rest of the delivered weight is outside
this pair and is included in every experimental denominator.

If the same positive-gap thermal time acts on these modes, one
report's advance π/2 and the proposed time π²/log 2 give a gap
log(2)/(2π) in D units. At inverse temperature 2π the turning
to uniform ratio must be 1/2. The minus preparation passes this
necessary condition alone. Changing the phase branch, the
preparation or the identification of the physical energy
changes the test. The delivered three-level reader and this
two-mode reader ask different questions. Their population
difference leaves the [three-level modular result](../../scatter/ECHO.md)
intact. It excludes using this line as a common equilibrium
standard on all three preparations. A negative tracer and a
neutral giving the same frequency also leave the particle
identity and its rest energy unresolved.

**Checks and precision.** The [Collider](return.mjs) pays all
electric terms once per matching. At most one active edge moves
the tracer on each branch. The helper calculation serializes
disjoint equal-price gates, which changes only a common phase.
OPH separately exponentiates each whole matching. In the population
experiment use ε = √(32/(2 × 2³⁶)) + 10⁻⁹ per frequency. Each
real or imaginary comparison then has error at most 3.5ε. The
known unit trace fixes the combined diagonal term. Each of 28
pairs adds at most 2 × 3.5ε/8 to a mode weight because the phase
ratios are fourth roots of unity. Divide opposite interval ends.
The rounding allowances include the final multinomial bin.
Under independent draws per question a union bound over 384
line frequencies and 768 population frequencies gives exception
at most 2,304 exp(−32). This bound is conditional on the supplied
preparations, readout and simulated probability laws.
