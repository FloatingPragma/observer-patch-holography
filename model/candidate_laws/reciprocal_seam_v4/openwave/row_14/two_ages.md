# Can the same charge reader work at two unknown ages?

**Yes, if the receivers leave one address unresolved.** With either count
52 or 64 hidden from the receiver, one fixed terminal test identifies N on
over .770% of N attempts and P on over 1.172% of P attempts. The ideal
reader never reports the other class at either age. On those same N
reports the mean charge inside each of four apertures is positive and
the complementary charge negative. A different stop can fool the test.

[Predictions](two_ages.json) · [Calculation](two_ages.py) · [Checks](test_two_ages.py) · [Known-age comparison](coincidence.md)

## A single contact carries the difference

Release the [same six signed inputs](../row_13/escape.md#one-launch-and-one-release)
on the twelve holders from 1557806156 to 1557806862. Level 202, radius
7,904, release `20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`
supplies the priorities. These are simulated follow-ups with both ends
live, zero exterior and parked faces. On fresh launches stop after 52 or
64 continuing local counts including waits. Withhold the count, minority
position and launch class from the receiver. The two calibration ages
were used in the earlier profile study. No intermediate detector acts.

* In sites 0…9 require nine occupied reports. Record their positions and
  signed charges from the electric differences. Keep the colour names
  coherent. The first nine thereby determine the total balancing charge.
* On sites 10 and 11 require one vacancy and one companion, an upper
  for a neutral nine, a lower for a positive nine. Preserve the two
  alternatives for the companion's position. For a lower this includes
  erasing any copy of the last electric reading, which differs by three
  in thirds. Only that internal cut can distinguish the two placements
  electrically.
* The first nine records select a two-dimensional pass space described
  below. On yes, report N with the upper or P with the lower. On any
  miss abstain and score zero. The same recorded nine supply all
  charge comparisons. The receiver need only know the two possible
  ages, even if the choice depends on the launch.

The aperture admits 2,520 layouts per class. Each has two possible last
addresses and five colour directions per address. The test assumes a
joint coherent analyser on these ten alternatives. It uses no coherence
between different layouts.

## Why one unresolved choice suffices

At each layout put the three output columns of the **opposing** class at
52 and those at 64 side by side. The first five coordinates correspond
to companion position 10, the next five to 11. Add the
[encounter direction D](coincidence.md#a-unique-colour-question-in-each-word)
for each address separately, giving a ten-by-eight matrix B. D is the
product of the two alternating colour triples, with the last contact
applied if positive ranks three and four meet there. Use the projector
onto the orthogonal complement of the columns. The observed layout
and these eight calibrations determine the projector without using
any target-class column or charge moment. Calibrating each opposing
column requires its conditional ray including the phase between the
two endpoint alternatives. No phase between columns is needed.

Orthogonality excludes the wrong answer for every coherent minority
choice at either stop and for mixtures of the two ages. It also excludes
the [preceding sweep's determinant alternatives](coincidence.md#which-separated-alternatives-does-this-reject)
with three positives on each side of the central cut. These exact
implications assume ideal calibration. The computed B has rank eight
on every layout, with least singular value above .00016.

**Why preserve an address?** Suppose every occupied site and charge was
copied before the colour question. On all 16,632 eligible words for each
class, even allowing the nine to extend beyond site 9, the opposing six
columns alone span the five colour directions in this calculation.
The minimum of the fifth singular values is above .000036. A positive
acceptance effect with zero probability on all six has to kill their
span. Hence no such word can pass unambiguously in that detector class.
This numerical rank comparison concerns the two enrolled ages and the
required companion type. It establishes no universal minimum for other
instruments.

## What the observers can infer about the profile

For each accepted N word use the mean a of the nine occupied positions
xᵢ, without charge weights. At radius r sum their charges qᵢ inside
|xᵢ−a| ≤ r. Keep the same origin for a second comparison without bins,

    M(a) = Σᵢ qᵢ (xᵢ−a)²,       F(k) = Σᵢ qᵢ cos(k(xᵢ−a)).

The zero-frequency response is zero and F″(0) = −M(a). The cosine is a
weight on recorded charges. These are one-dimensional signed moments in
enrolled link units. They do not measure a scattering cross section.

| Per original N attempt, both calibration ages | Uniform bound |
|---|---:|
| Enclosed means at radii 1, 2, 3 and 4 | each > .00060 e |
| M about the mean, median or midpoint of the extremes | each < −.019 e link² |
| M about the mean position of the eight nonzero charges | < −.019 e link² |
| F(π/6) about the nine-position mean | > .00172 e |

These bounds on the rounded banks also hold if the initial class is
known to be N and the colour test is removed, keeping only the same
layout and upper condition. As a null comparison, permute charges uniformly on the eight
nonzero sites of each recorded neutral layout after selection. This
gives zero in every signed mean above.
Thus a real signed contrast is present before identification. Merely
recognizing that contrast would not identify the launch.

Also require one weak report in each consecutive triple of the nine.
The same records give **over .178% of N attempts and .349% of P attempts**
passing with the three regional charges, permutations of (2,−1,−1)
or (−1,2,2) respectively in thirds. On these N trials M stays below
−.00027 e link² at the first three centres. But using the mean of the
eight charged sites gives **above +.00086 e link²**. The enclosed charge
at one link about the nine-position mean now takes either sign across
launch choices. F(π/6) there remains above .000020 e. The narrower
sample has a real centre dependence.

## Failures and controls

* Copy only the companion position before the terminal colour test, even
  to an unread record. Geometry and the raw profile remain unchanged.
  Each detector now gives a wrong tag on over .377% of opposite-class
  attempts at both ages.
* Freeze the calibrated test and try counts 56 and 60. These stops were
  omitted from the fit. Each detector accepts **over .641%** of wrong
  launches at both stops. No identification over the whole interval
  follows.
* The two direct encounter words in the receipt reach the aperture with
  certainty. Applying the final meeting to the two determinants gives
  zero acceptance. Omitting that one colour rotation instead gives .03063
  for N and .05515 for P. For the separate minimum-price split
  CCLCU00CCLCU, giving the fragments three sweeps before measurement
  yields .000592 and .000841 respectively. Earlier separation followed
  by reassembly can pass.

The reports identify a launch family on a finite apparatus. They do not
identify a persisting proton or neutron, a conserved breakup threshold,
or the sign of a mass difference.

## Precision and replay

The [36-setting banks](../row_13/escape.md#how-36-binary-frequencies-suffice)
store frequencies or signed scores in units of 10⁻¹⁰. All scores include
misses. Integer leading minors check the inequalities on the two
three-column subspaces. An absolute error ε per mean costs less than
7ε on that class, including preparation, calibration and rounding.
For example ε = 10⁻⁷ retains all definite signs. A measured wrong rate
at most ε on each opposing basis input implies at most 3ε throughout
that class by positivity. The exact ideal zero comes from the definition
of the projector.

The numerical singular values use the **unnormalized** columns at the
given layout. An operator perturbation η below the smallest singular
value preserves rank. The paired projector can then change by at most
η/.00016 in norm, by bounding the residual of each new null vector
against the original columns. A direct QR check uses normalized columns
in a different order. No propagation enclosure or achieved measurement
precision is assumed.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$p.two_ages"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_two_ages"
~~~

Add `--mounted` to the first command to check the archived wiring.
