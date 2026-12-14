# Which neutral reading accompanies the lowest charged doublet?

**A Level 202 receiver can recover a quantum comparison on the
lowest stationary doublet of the neutral labels.** The answer
depends on where the receiver looks. Comparing the donor with
the neutral in the charged cell gives an inferred odd rate of 26%
on this line. Looking one step toward the middle gives 52%. The
fourth neutral in path order gives 81% overall and over 75%
at each charge position. The middle of this guide predicts where
to read that label better than the cell reporting charge.
The [two-order test](donor_turn.md) measures which operation
requires transferring a neutral label to the donor.

[Two-sign experiment](displacement.py) · [Probabilities](displacement.json) ·
[All stationary alternatives](displacement_scan.py) ·
[Independent 630-word comparison](test_displacement.py) · [Replay](README.md#replay)

## 2a · Weigh the change in a neutral preparation

Use the [Level 202 replica](level_202.md) at radius 7,904, seed
2026120202, release `20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The [path receipt](level_202.json) gives the four alternating fields,
compensators and priorities. The camera supplies the opening and
wiring. All trials below are follow-ups on that wiring.

Keep the lower at 1557804865 parked. The strict opening between
1557804866 and 1557804867 supplies the second lower. Retain all
four reports and make the same correction as in the path receipt.
Call 1557804867 the donor D. Number the remaining eight holders
in order from 0 through 7.

    1557804864 1557804352 1557804355 1557804354
    1557806465 1557806476 1557806470 1557806471

Deliver the upper from 1557804866 to site 0 by transposition
through D, restoring D. Supply three further uppers and four
vacancies. Prepare one upper and one vacancy per pair. Compare
their exchange sign and on a plus apply the weak centre on the
first seat. Either answer gives the odd pair. The charge and
all electric readings are the same in both orders. Use adjacent
pairs (0,1) through (6,7), or transpose the seats to pair j with
j+4 for j from 0 to 3. Use whole swaps with their reciprocal
writes. The latter preparation has better overlap with the lowest
two lines in this comparison. The preparations, detector settings
and frequency windows were selected on the simulator.

Compare leaving the lower at D with exchanging D and site 0.
The receiving arm evolves in **both** alternatives. D waits.
Use the two [enrolled matchings](level_202.md#2a--repeat-the-weighing-on-the-measured-contact-order)
in order. A sweep takes two continuing records at every participant.
For each preparation isolate one stationary frequency difference
by the sign experiment below. Report the difference per count
after subtracting the mean of two sharp waiting differences, one
with the lower transferred to site 0, the other to site 1.
The duration column is a calculation of the incident electric
and exchange costs on those lines, with the same subtraction.

| Neutral pairs | f | Clock | Duration | Same cell | Neighbour toward middle | Fourth neutral |
|---|---|---:|---:|---:|---:|---:|
| Adjacent | −1, −2 | .00036438 | .00025932 | .781382 | .574182 | .289848 |
| Adjacent | 0, −3 | .00326226 | −.01019153 | .773228 | .570853 | .285241 |
| Across | −1, −2 | −.10806155 | −.15912005 | .256434 | .521873 | .806060 |
| Across | 0, −3 | −.10935168 | −.15998109 | .256109 | .521092 | .805745 |

The first two columns of prices use radians per continuing count.
A negative entry means a lower price on the transferred arm against
this reference. The across trial compares the least mean incident
prices among stationary lines in the two accessible sectors.
Their backgrounds have different exchange costs. A constant price
per lower cancels in every trial.

For charge at j the last three columns use D and respectively
the other seat of the same two-holder cell, the next seat toward
the middle cut, or site 4 for j < 4 and site 3 otherwise. Sum
the joint charge and odd probabilities over all j. This counts
every charge location once. For the across preparation the fourth
neutral gives conditional odd probability above .75 at **each**
location. A product of two neutral labels gives odd probability
at most 1/2, by the [swap bound](companion.md). Mixtures preserve
this inequality even with a different mixture at each recorded j.
An observer who always examines the other seat of the same cell
misses this evidence of entanglement.

### What changes under a push?

Use X = floor(j/2) for the cell reading. A supplied charge
pulse gives phase exp(i k X) on the transferred arm. Define
the recoil at t sweeps as the slope at zero of the mean X after
this pulse. Compare with the slope of finding the lower across
the middle cut together with the specified odd answer. The
instrument measures these derivatives by finite sign comparisons.

| Pairs | f | Recoil at 1 | Recoil at 2 | Across cut at 5 | Across cut and fourth neutral odd at 5 |
|---|---|---:|---:|---:|---:|
| Adjacent | −1 | .104107 | .562560 | .750016 | .195463 |
| Adjacent | 0 | .106629 | .559735 | .730439 | .189453 |
| Across | −1 | .395759 | .701000 | .635942 | .540420 |
| Across | 0 | .393833 | .700835 | .633310 | .541486 |

On the across trial with f = −1, dividing elapsed sweeps by
the recoil gives 2.527 after one sweep and 2.853 after two,
in sweeps per squared cell. A constant free drift would give the
same answer. The finite ends and other lines participate here.
The [bare interior inference](source_push.md) requires its own
translation and preparation hypotheses.

A more permissive control attaches a fixed conditional odd rate
to **each** charge site. Infer all eight rates on the stationary
trial. Multiply them by the corresponding charge slopes and add
on the far side of the cut. For the same-cell reader the prediction
misses the joint slope by over .003 at every tested stop on both
preparations and all four fields. The fourth-neutral reader on
the across preparation also misses by over .001. The correlation
itself responds to the charge intervention. This test permits a
response of the surrounding neutral material.

## 2a · Obtain the readings without supplying stationary vectors

Ask for the sign of exchanging D and site 0. Keep both signs.
After the release ask again, requiring one lower on these two
holders. Multiply the signs, scoring zero on a miss. Resolve
zero by a fair coin. Use independent copies with a final lower
phase 1 and −i on site 0. As in the [single-end clock](single_end.md),
the two plus probabilities give the complex score
(2p−1)+i(2q−1). D and the receiving arm compare the launch,
stop and terminal answers. No record distinguishes the two
orders during the comparison.

Let B and C be the untransferred and transferred sweeps.
The initial neutral preparation is d and J exchanges D with
site 0, delivering the lower. With n and m sweeps before and
after a middle operation V of duration t sweeps the score is

    ⟨B^(n+t+m) d | J† C^m V C^n J d⟩.

The packed order undergoes ordinary release throughout. The
insertions below act as identity on that order apart from its
ordinary sweep. Independent n and m are each sums of sixteen
uniform integer delays from zero to W−1. Use W = 16,384 for
adjacent pairs and 262,144 for across pairs. Rotate the final
phase by exp(i α(n+m)). Use the receipt's setting α in radians
per sweep. Both outside delays together require up to 8,388,576
sweeps on the matched clocks.
The pulse test adds at most 32,753. These are assumptions about
the follow-up apparatus. They do not extend the archive.

For the blank take V = C^t. Half the negative argument of the
blank ratio at t = 1 to t = 0 gives the raw clock on the
short branch. Add half the sum of the two one-count waiting
arguments. Obtain each waiting score by the same two signs
with exchanges parked, transposing sites 0 and 1 before and
after the outer wait. The electric increment on transfer to j
sums ((E+3)²−E²)/108 over the join and the links up to j.
The waiting prices alternate −(2f+3)/36 and zero.

For a site probability insert its charge projector P after the
middle interval. Average the ordinary score and the negative
score with a π pulse on the lower there. This gives the action
of P on the transferred order. For an odd comparison use a
separate binary detector Q on D and the selected seat. It
fires only on two neutral labels of odd exchange sign. The
complement is a single coherent outcome, including a lower at
D. On matched copies choose equally between the original score
and its negative with this detector applied, scoring zero if
it fires. The retained operation is I−Q, so the difference
gives PQ/2. This selective instrument is supplied. Recording
the separate charges on the complement would destroy the
required interference.

For t = 0 divide each score by its blank, doubling the joint
one. For t > 0 additionally choose one of the three cell cuts
uniformly at the start of the middle interval. Reverse the
phase of the lower on its left within the receiving arm.
The mean insertion is G = 2X/3−1. For question Y = P or PQ
the ratio with the same normalization gives ⟨Y(t)G⟩ on
the isolated line, where Y(t) = C⁻ᵗ Y Cᵗ. Differentiating
exp(i k X) gives −3 Im ⟨Y(t)G⟩. Weight the charge slopes by
cell number and sum to obtain the recoil. The five stops
are 1, 2, 3, 5 and 8. The [independent slope test](test_displacement.py)
applies both signs of k = .00001 to the resolved line directly.
The central differences agree within .000001.

### A downward transition on the same line

Insert the pulse at k = .1, an independent delay of sixteen
uniform draws from zero to 2,047, then its inverse. Rotate
the final score for this delay at α plus the selected offset.
On another copy add one sweep inside the pulses without adjusting
the rotation. The negative phase of the ratio, less the raw
blank phase advance, measures the transition angle. The
modulus relative to the zero-stop blank gives the transition
probability times the delay attenuation.

| Pairs | f | Relative angle per sweep | Probability before correcting attenuation | Incident cost change per count |
|---|---|---:|---:|---:|
| Adjacent | −1, −2 | −1.159287 | .00061585 | −.290173 |
| Adjacent | 0, −3 | −1.160174 | .00046174 | −.267668 |
| Across | −1, −2 | .215688 | .00519377 | .158999 |
| Across | 0, −3 | .214799 | .00524057 | .158926 |

The [receipt](displacement.json) includes a second transition for
each setting. The duration changes follow from the incident
records of the resolved lines. A pulse reaching a lower line
does not imply spontaneous decay. Halving the exchange rate
while preserving every electric write and visit drops the
zero-stop blank modulus from above .020 to below .001 at
every original setting. Keeping a mark of the transfer order
would give zero.

## 1 · Why these readings select the stated signals

List the eight neutral labels in arm order. When the lower
occupies j, put the neutral at D into slot j on this list.
A physical exchange on the arm permutes the corresponding
two slots and also the charge position. The electric readings
are unique on the tree with fixed exterior. Thus each charged
exchange is the product of those two permutations. A neutral
exchange permutes just the list. This gives a direct check on
the sign comparison with D. At charge site j it exchanges
neutral slot j with the chosen slot.

Every pair starts odd under interchange of upper and vacancy
between its ends. The product is invariant under a common SU(2)
on the two neutral labels, as is each exchange. With four uppers
the invariant space is the kernel of the sum of single
vacancy-to-upper changes. It has dimension 70−56 = 14.
Indeed at zero weight the raising and lowering norms agree,
and lowering from five uppers is injective by their commutator.
There are 14 untransferred and 112 transferred directions.
In the latter the seven arm neutrals must have total label
spin 1/2 to couple with D to a singlet. For each resolved
line this yields a two-dimensional arm representation, compared
with D at fixed overall inventory. This SU(2) is a symmetry of
neutral permutations. The registered spatial port maps give
no such identification of upper and vacancy.

For an untransferred frequency b and transferred frequency c,
each averaged delay contributes the sixteenth power of

    (1/W) Σ₍₀≤r<W₎ exp(−i r(c−b−α)).

At chord distance h from resonance its base has modulus at most
2/(Wh). The [spectral check](displacement.py) tests all 1,568
differences. On adjacent pairs one is within .000005 and every
other one farther than .00086. On across pairs the bounds are
10⁻⁸ and .000073. The largest unwanted multiplier is below
4 × 10⁻¹⁴. On matrices taking packed to transferred inputs
the delay acts diagonally in the two sweep bases. Its unwanted
part thus has the same norm bound in Frobenius norm. Apply it
to the initial cross term of norm one and to J of norm √14.
With the two independent delays the total unwanted amplitude
is below 10⁻¹² for every contraction inserted. Dividing by the
blank cancels the surviving preparation and return factors.
For the third delay one intermediate frequency is within
.000011 and every other one farther than .008. Its attenuation
factor exceeds .9995 by centring a uniform draw and using
cos x ≥ 1−x²/2.

For the adjacent preparation the charged line has squared
projection above .98 on the space formed by replacing one
neutral in that same stationary background, with arbitrary
amplitude over positions. In the slot coordinates this is
the sum over j of the squared overlaps with the background
at each charge position. The high same-cell sign can largely
come from displacing one member of a correlated pair.
The [full word replay](test_displacement.py) builds the two
physical sectors of sizes 70 and 560, sums binary delay choices
and reproduces the sign comparisons without a singlet reduction.

### Is there a lower stationary line with that sign?

Fix one lower on this arm, all other arm seats upper or vacant,
and a neutral at D. Keep the two matchings and electric fields.
Use the [two-visit duration reader](duration.md). At a sweep
start measure each generator H as the electric price plus
2g times the sum of active odd probabilities on copies.
For the second generator first apply A, the first visit.
The mean is the expectation of (H₁+A†H₂A)/2. Subtract the
common mean sharp electric price. In the table the minimum
is over stationary sweep lines in each sector. Clocks use
phase modulo a turn. Ordering by mean duration avoids choosing
a global logarithm.

Let T be the sum of transpositions of the seven arm neutrals
in order, skipping the lower. It commutes with the visits
since hops preserve that order and a neutral exchange only
permutes it. The identity for a pair of spin halves,
Sᵢⱼ = I/2 + 2sᵢ·sⱼ, gives T = J² + 21/4 with J the sum of
these label spins. The possible spins 7/2, 5/2, 3/2 and 1/2
give the four rows. Each copy of an irreducible representation
contains exactly one direction with three uppers. The number
of copies at each spin is the difference of adjacent binomial
coefficients, 1, 6, 14 and 14, times eight charge positions.

| T | Lines | Least duration for −1, −2 | Least duration for 0, −3 | Greatest same-cell odd on that minimum |
|---:|---:|---:|---:|---:|
| 21 | 8 | −.000174 | −.001567 | 4/7 |
| 14 | 48 | .107560 | .106338 | below .471 |
| 9 | 112 | .227743 | .226688 | below .404 |
| 6 | 112 | .364271 | .363410 | below .257 |

The [scan](displacement_scan.py) diagonalizes the 280 directions
with three mobile uppers. Their sweep frequencies are simple.
Charge phases, durations and sweeps commute with common neutral
rotations, so the same matrices act at every weight of a given
spin. To maximize the same-cell odd answer include D. Within a
single frequency the arm spin and D split into two integer
spins, each containing one zero-weight direction. The odd
question summed over charge positions commutes with common
rotations including D. Its maximum is therefore attained at
zero weight. The two basis vectors there are the three-upper
arm with D upper and the full complement. They have identical
diagonals, so add the magnitude of the off-diagonal entry to
the diagonal. At T = 21 the arm is symmetric. Each comparison
with D gives the mean over seven seats, bounded by 4/7 by
[the symmetric-sector identity](companion.md).

**Every other stationary line has a lower accessible transition
on this arm.** At each field the scan checks both signs of
the .1 pulse on all 276 nonminimal lines. Each has a destination
lower by over .098 radians per count in duration price, with
relative sweep angle between −1.37 and −.10 and transition
probability above .000055 under either sign. A pulse acting only
on the charge preserves T. The four minima therefore have no
such transition. These bounds cover single frequencies including
arbitrary superpositions within their spin multiplicities.
They concern transitions induced by the pulse. They impose no
lifetime or minimum for a different background or release.

### Resolution and scope

The numerical checks use normalized spectral columns, with
orthogonality and sweep residuals below 10⁻¹¹ and distinct
chords above 2.2 × 10⁻⁷ in the scan. Assuming this residual
accuracy including gate arithmetic, each column has a spectral
point within 10⁻¹¹, exhausting the dimension. The norm in
other eigenspaces is below .000046 by the chord gap. The
vector error after choosing phase is below .00007. This also
identifies the T block, whose distinct eigenvalues differ by
at least three. Each mean generator has norm below 5.6, so
the price difference error is below .0016. A transition
amplitude changes by at most .00014. The scan tests differences
over .10 and probabilities above .000060 before these errors.
The displayed digits are replay values.

Allow 10⁻⁹ absolute error per calculated binary probability.
Each complex score then has error below 3 × 10⁻⁹. Blank
moduli exceed .019, so the normalized readings have errors
below 5 × 10⁻⁷ per site including the factor two. Allow
.000005 on an odd sum, .00002 on a recoil, and .0000002 on
the clock per count. The pulse comparisons have modulus above
.00002, giving angular error below .00031 by the two phase
errors. These are resolutions on simulations. A count experiment
needs sampling errors and calibration of coherent delays and
the selective detector.

The response rules out attaching a fixed conditional label to
every charge hit. It permits a mobile disturbance of the neutral
background. The neutral doublet supplies neither a calibrated
spatial rotation nor an exchange of two independent charged
signals. The signed changes against a prepared background give
no absolute electron rest energy or conversion to laboratory units.
