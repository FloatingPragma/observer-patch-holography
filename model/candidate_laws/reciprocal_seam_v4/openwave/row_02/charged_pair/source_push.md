# Weigh a negative charge from two crossing counts

**Observers recover an inertia of 2.0001337 to 2.0001346 sweeps per
squared cell on the first setting.** They also infer how hard the
second charge pushed and predict a separate clock reading on the
original localized charge. The sole inputs to the reader are the
probabilities of finding one lower beyond a cut after one and two
sweeps. No fitted rest energy, programmed momentum, supplied moving
eigenvector or keV value enters.

[Experiment and reader](source_push.py) · [Probabilities](source_push.json) ·
[Independent calculation](test_source_push.py) · [Collider replay](gap.mjs) ·
[Scalar identities](Gap.lean) · [Commands](README.md#replay)

## 2a · Hold one lower, then use a second as the source

Use the [formation path](formation.md#one-contact-supplies-both-alternatives)
in order, numbered 0 through 15. Level 4, seed 2026120113,
release `20261203-electric-seams-v1`, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
These are simulated follow-ups to the archived wiring and order.
Keep the [balanced exterior](gap.md#2a--what-the-holders-compare),
both collars and both charge answers at the strict preparation.
Count all continuing records from each named operation, including
waits. Booked permutations, pulses, sign questions and alignments
are supplied instruments. Every whole swap carries its reciprocal
writes. Every priced count includes all fifteen guide links.

1. Move the repaired lower from 1951 to 1950 by a whole exchange.
   Use the cell 1950–1938. Start sharply on its inner holder, or
   measure the sign of the whole swap and reverse the outer phase
   on a minus answer. Both answers give the even input after
   correction. On each trial hold the cell for the sum of 24
   independent delays uniform from 0 to 3, using its registered
   contact. Retain every trial. This is the receiving contact of
   the [single-arm clock](single_end.md).
2. Distribute this one charge coherently over four cells on
   holders 8 through 15, with equal amplitudes and the same
   within-cell order. One implementation reads the joint sign
   of exchanging the first two cells, then the joint sign of
   exchanging the first pair of cells with the second pair.
   After each minus answer reverse the lower phase in the newly
   reached half. Each joint question preserves the internal order
   without recording it.
3. For the push, rotate the vacancy at 7 to 15 by successive swaps.
   The four cells now cover 7 through 14. Transpose the lower at
   6 with the vacancy at 15. Wait one count with exchanges parked,
   exchange the two sites of every cell, wait again and restore
   the sites. Repeat this two-count pulse n times. Undo the
   transposition and rotation. For the opposite push reverse
   cell order before this procedure and restore it afterwards,
   preserving inner and outer. For the blank leave the second
   lower at 6. The pulse uses shared links. The source returns
   before free motion.
4. Release all seven receiving contacts in the two registered
   matchings. The donor arm and join wait. After two or four
   continuing counts from release, holders 4130, 4142, 4137 and
   4139 report whether any has the lower. Compare their records
   with 4131. Use fresh copies at each stop. The four probabilities
   in each bank are in sweep order, inner then even. Each pair of
   banks gives the reversed route first, then the ordinary one.

The crossing is 4131–4130. The first matching only mixes positions
inside cells. The second can move by one cell. The current across
the middle cut at the second sweep therefore needs precisely the
four prepared cells. Both stops have complete predecessors. This
argument gives no boundary-free third stop.

## 1 · What impulse do the electric writes supply?

Each link carrying both transfers pays the cross term

    [(e+6)² − 2(e+3)² + e²] χ = 18χ.

Moving the first charge one cell farther right adds two shared
links. Its own alternating price changes sum to zero. The two
waits average out inner and outer differences, so the phase
increment per cell is −72χ for the ordinary route. Reversal gives
+72χ. The registered χ = 1/108 predicts magnitude 2/3. The blank
predicts zero. This derivation is checked after the inference.

On separate trials use an equal superposition at corresponding
sites one cell apart, with the same writes. After a single pulse
read the even swap sign, also with a −i pulse on the farther
position. The two plus probabilities are (1+cos K)/2 and
(1+sin K)/2. All six choices give the same numbers. The positive
route gives .89294363039 and .80918490153. These checks stay
outside the charge reader.

## 1 · Why the two starts isolate the same line

Write g for the exchange rate, 2d for the outer minus inner electric
cost and w² = g²+d². The held generator after removing its scalar
part is −gX−dZ in the usual two-order Pauli basis. Its lower line
has direction (x,0,z) = (g,0,d)/w. The inner and even starts
have lower minus upper weights z and x. The randomized hold keeps
both populations. It reduces their coherence by

    |(1 + exp(2iw) + exp(4iw) + exp(6iw))/4|²⁴
      = |cos w cos(2w)|²⁴ < 10⁻¹⁴

on every tested setting, including the changed gains. The receipt
keeps the residual. With .625 < w < .79 the same bound follows
from the maximum at the lower end of the positive lobe and the
small negative lobe. The charge error allowance includes it.

For a spatial phase K let P select the inner position. After removal
of common phases the two turns are

    A = B(0),       B(K) = [ c              i s exp(−iK) ]
                          [ i s exp(iK)    conjugate(c)  ]
    c = cos w + i(d/w) sin w,    s = (g/w) sin w,    U = B A.

At zero pitch the held lines are also the lines of U. The current
in a sweep is the change of inner probability in the crossing
turn, J = A†(B†PB−P)A = i U† ∂U/∂K. Its trace is zero. Thus the
two lines give opposite currents even after the same kick.
Multiply each change of right-side probability by four to remove
the initial weight per cell. For each sweep the two starts give
zJₗ and xJₗ where Jₗ is the response of the lower line. Their
first-sweep differences under opposite pushes determine t=z/x.
Use x=1/√(1+t²) and z=tx to recover Jₗ by taking x times the even
result plus z times the inner result. This uses all outcomes.
The two blank inputs give .5 at both stops.

## 1 · Remove the response of the other line

Let F(K) and G(K) be the odd parts of the first and second
lower-line currents, using half the difference at opposite pushes.
F is proportional to sin K. The second sweep measures U†JU.
Each factor has harmonics through order one, so G/sin K is a
quadratic or lower polynomial in cos K. Therefore

    cos K = F(2K)/(2F(K)),     a = F′(0) = F(K)/sin K.

Take the positive short branch. The reader checks .7 < cos K < .85
and resolves the first four sines. Interpolate G(nK)/sin(nK) at
n=1,2,3. Evaluating at 1 gives b = G′(0). Evaluation at cos(4K)
predicts a separate comparison. This removes the finite impulse
without a small-kick approximation.

Put θ = 2w, q = cos θ and p = s². The half trace of U is
q+p(1−cos K). For the branch with multiplier exp(iθ) at rest,
the curvature of minus the angle is κ = p/sin θ. Directly from
B, F(K) = x s cos(w) sin K, giving a = κ(1+q). For the next
sweep differentiate the expectation of U†JU at zero pitch.
Differentiating J gives a. Since U′ = −iUJ, the two other terms
give −2 sin(2θ) times the squared off-diagonal current between
the lines. This square is p because J² = pI and both diagonal
currents vanish at rest. Hence

    b−a = −4κ(1−q²)q,     b/a = (1−2q)²,
    q = (1−√(b/a))/2,     I = 1/κ = (1+q)/a.

The branch uses q < 1/2 from the calibrated contact window. Inverting
the first slope alone would assign a different inertia. The same
rotation gives w = arccos(q)/2, g = wx and the predicted held shift
h = w−g. The inferred push and the quadratic-price hypothesis also
predict the initial write f from 2gt = (6f+9)K/72.

## 2a · What the counts resolve

| Initial f | I in sweeps per squared cell | Predicted h in radians per continuing count | Fourth G predicted | Fourth G observed |
|---|---:|---:|---:|---:|
| −1, −2 | 2.0001337 to 2.0001346 | .00012279494 to .00012279534 | .18052086 to .18052150 | .18052117 to .18052120 |
| 0, −3 | 2.0012031 to 2.0012040 | .00110446539 to .00110446677 | .17807341 to .17807412 | .17807375 to .17807378 |

The first three pushes suffice for the fit. The fourth checks
the two odd currents. The inferred K lies within 3.3 × 10⁻⁸ of
2/3 on the registered runs. Each predicted field lies within
7 × 10⁻⁷ of the recorded integer. The separate [clock](single_end.md)
and [mobile interference](gap.md) results fall inside the predicted
ranges. All four settings use interval arithmetic with 10⁻⁹
absolute allowance per simulated probability including rounding
and residual coherence. These are deterministic calculations.
Finite trial counts would require sampling uncertainties as well.

* Add .01 max(0, |e|−3) per link and count on the first setting.
  Every single-charge guide write keeps the original price.
  The shared links now give K near .726667. The measured inertia
  survives. Insisting on a single quadratic price would require
  f near −1.041284, incompatible with the electric record.
* Reduce every exchange gain to π/5 with the original prices.
  The push survives and the inertia moves to 2.7532197 through
  2.7532206. Both controls keep routing, charge labels and
  orientation symmetry.

This weighs the response of one negative lower to a second lower
on the declared guide. The local line survives the hold. Spreading
it over four cells and withdrawing the source are operations of
the apparatus. A price common to each conserved lower cancels.
The field dependence, the [exchange tests](fork.md) and the
[lower finite-end line](gap.md) limit the interpretation. These
readings alone supply neither a free electron identification nor
a laboratory mass.
