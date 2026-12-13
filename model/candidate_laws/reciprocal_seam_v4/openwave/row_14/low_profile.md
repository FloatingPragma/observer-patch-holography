# Do three even pairs and a low mean price identify a neutral or positive nine?

**Every private input to either low preparation can give all six charge
patterns.** This holds at counts 52 and 64 with the companion mobile and
all three colour signs measured. Even after specifying the charge of the
nine and an opposite choice of central sign, a rare coherent comparison
can still recover the whole private input. The low-price tests therefore
leave the identity of the nine ambiguous on this reader.

[Readings](low_profile.json) · [Calculation](low_profile.py) · [Checks](test_low_profile.py)

## One charge comparison

Use the [low preparation](../row_13/protected_split.md) or its
[three additional filters](../row_13/filtered_split.md). Both supply an
isometry from six private labels. These differ from the original signed
launches of the [two-age experiment](two_ages.md). Keep the same twelve
holders, zero exterior, electric writes, isolated path, parked faces and
both end vacancies in motion. Release `20261203-electric-seams-v1`,
Level 202 radius 7,904, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`
supplies the contacts and priorities. These are simulated follow-ups.
Stop fresh copies at 52 or 64 continuing local counts including waits.
All rates are per released trial. Preparation costs are separate.

1. In the first ten holders require nine occupied places. At 1557806850
   and 1557806862 record the address of the one occupied companion.
   An upper there leaves a neutral nine (N), a lower a positive nine (P).
   Require these outcomes and retain the address in either case.
2. Group the nine by current occupied rank into three consecutive triples.
   Require two colours and one weak report in each. Require even signs
   together on positive ranks (1,2), (3,4), (5,6). These signs commute
   with the charge and occupancy questions. The joint sign projects
   onto one ray in the five colour directions. It kills a product of
   two alternating colour determinants in ranks 1–3 and 4–6.
3. In N the single upper defines the minority triple. In P the single
   lower does. The other two triples have charges −1/3 each in N and
   +2/3 each in P. Use units of the signed-nine charge e. Compare
   the enclosed charge q within two links of the unweighted mean
   position of the nine. It uses their recorded charges and positions.
   No address of a particular original constituent is assumed.

The uniform neutral sector supplies amplitude 1/√6 for each arrangement
of two uppers and two vacancies at the four neutral positions. The
calculation restores those alternatives before reading occupancy.

## What the charge records distinguish

Every pattern below occurs with probability above .000006 on **every**
normalized private input, including coherent combinations, for each
preparation and age. Use sharp positions here. The table gives the
conditional mean of q on each pattern. The middle column gives bounds
uniform over inputs or witnesses of different signs. The next column
mixes all six private labels equally before the original low release
and stops at 52.

| Minority triple | Charge comparison | Equal mixture | Uniform layouts |
|---|---|---:|---:|
| N1 | below −.14 | −.5482 | −13/45 |
| N2 | some inputs below −.12, others above .60 | .2514 | 26/45 |
| N3 | below −.14 | −.3924 | −13/45 |
| P1 | above .10 | .5857 | 32/45 |
| P2 | below −.05 | −.2644 | −7/45 |
| P3 | above .10 | .4848 | 32/45 |

The last column enumerates ten possible hole positions and three possible
weak positions in each triple with equal weight. The same signs occur
there without any dynamics. Even though individual means differ, the
middle versus outer pattern alone is therefore a poor test of binding.
Pooling the three minority positions gives a stronger caution. At **each**
preparation and stop, for **either** total charge, one input gives mean
central charge below −.05 and another above .30.

The 36 [calibration probes](../row_13/reader.md) give two means on all
attempts per pattern. Count the success bit and the charge multiplied
by that bit, assigning zero to misses. Reconstruct their six-by-six
Hermitian matrices G and H from the sharp launches and real and quarter-turn
pair superpositions. The tests bound H−cG directly. A matrix with both
signs supplies witnesses on both sides of c. At total absolute error
10⁻⁸ per recorded mean including rounding, each matrix costs less than
16 × 10⁻⁸ by row sums. For a conditional threshold c the tests allow
1+|c| times that error and a further factor three for a pooled test.

## Can preserving the private input resolve the ambiguity?

On other copies record just the sign pass, the end answer and one of two
questions on the nine. Either record the minority triple, or record whether
the enclosed charge is −1/3 or +2/3. In the second experiment leave the
minority unresolved. Supply coherent computation and erasure of all other
layout and field records inside the nine. Measuring every address as in
the first experiment would destroy that coherence.

For each outcome and fixed end address, let X contain the six passing
amplitudes for each of the four preparation and age choices, side by side.
Thus X has 24 columns and a row for each compatible interior layout. The
last two holders and their intervening electric reading are already fixed.
A single terminal operation on the nine can use

    R = √p X⁺,     R X = √p I₂₄

with X⁺ the left pseudoinverse, whenever the least squared singular value
exceeds p. The output ports record preparation and age and retain the
six-dimensional input. The apparatus needs the calibrated conditional
columns, including their relative phases inside each private basis.
Independent common phases of the four blocks do not affect the recorded
ports or the recovered private label. This is a numerical construction
using the simulated amplitudes. The sharp frequencies alone do not
calibrate this coherent receiver.

| Terminal question | Least squared singular value over both addresses | p per address |
|---|---:|---:|
| Any one of N1…P3 | 1.3142 × 10⁻⁷ | 10⁻⁷ |
| N, q = −1/3 | 2.1231 × 10⁻⁶ | 2 × 10⁻⁷ |
| N, q = +2/3 | 2.8156 × 10⁻⁷ | 2 × 10⁻⁷ |
| P, q = −1/3 | 3.2407 × 10⁻⁷ | 2 × 10⁻⁷ |
| P, q = +2/3 | 3.0769 × 10⁻⁷ | 2 × 10⁻⁷ |

The replay verifies contractivity and the identity directly. Accepting
either address doubles each ideal success rate. Each quoted charge branch
can thus return **the same private input** with probability 4 × 10⁻⁷.
For combined operator error δ ≤ 2 × 10⁻⁵ on a successful map, its
probability lies between (√p−δ)² and (√p+δ)². The tangent cone about
the ideal vector gives squared overlap at least 1−δ²/p, hence at least
.996, also with a reference. The input matrices have singular margins
above √p by more than δ. These are precision requirements on a supplied
receiver. They have not been measured in the archive.

**Scope.** The total and regional charges are genuine terminal readings.
Neither the three signs nor survival of the private information assigns
one of these charges to an input at all times. A different receiver
could select further subspaces. Nothing here transfers the low mean
cost to a particular conditioned outcome, proves a persistent proton
or neutron, or puts their masses on one reference.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -W error -m "$p.low_profile" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_low_profile"
~~~

Omit `--mounted` for deposited inputs.
