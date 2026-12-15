# How closely can the holders approach the separated price?

**Within .000042 on both inventories.** Any alternative as cheap as
the two-vacancy trial must still give a screened gap on more than
99.60% of N attempts or 99.16% of P attempts. Requiring 236 specified
vacancies still brings both prices within .00023 of the same floor.

[Predictions](separated_limit.json) · [Bounds](separated_limit.py) ·
[Independent wave checks](test_separated_limit.py) ·
[Coherent lower bounds](release_gap.md) · [Preparation](electric_contact.md)

## 2a · Keep the question and the two incoming lines fixed

Use the same Level 202 radius 7,904 follow-up, release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Park 1557807087 and use the 456 mobile places from 1557807085 to
1557806862, numbered 0…455. Keep the same charges, fixed exterior and
live writes. Count continuing records from release before A. At release
test both alternating triples, uncharged endpoints, and the stated
vacant interval on independent copies. These ideal targets pass with
certainty. On fresh copies pay to switch to a uniform A…G choice and
read its price without further motion. Remove only the parked link.

| Inventory | Certified floor | Trial with 236 vacancies below | Trial with two vacancies below |
|---|---:|---:|---:|
| N | .376588 | .376817 | .376628 |
| P | .593816 | .594033 | .593858 |

Prices are in radians per continuing record. For the first trial use
L=106, for the second L=223. Keep L+4 places on either side. The
intervening places are 110…345 or 227…228. These are guaranteed empty.
The actual gap can be larger.

## 1 · Translate the whole quartet by its mean address

For N use the [normalized shape vector](shape_floor.md) on both sides.
For P use the [anchored triple](electric_contact.md) on the left and
that quartet on the right. The anchored trial costs below .405527
and each quartet costs below .188296 before translation. Include both
guard hops. Let γ=π/28.

On a quartet side starting at address a, multiply the shape amplitude
by the following factor, where X is the arithmetic mean of the four
charged addresses and W=L−33.

    z = X − a − 18
    fₙ(z) = √(2/W) sin(π n z/W)  for 0 < z < W, zero elsewhere.

Every charge is within 17.25 of X by the span-24 construction. Thus
the side contains the entire support, with neither outer endpoint
charged. Use n=1 on the left quartet. Use n=1,2 for the two alternative
right columns.

For each shape, z ranges over a shifted integer lattice. On W consecutive
points the squared sine sums to W/2 by a geometric sum. Each mode is
normalized. **Orthogonality uses reflection of the whole side**, since
for a single fractional offset the two modes need not be orthogonal.
Shape weights are reflection symmetric. Reflection takes z to W−z
and gives opposite parity to the two modes. Their inner product and
the cross term of the isolated charged price both vanish.

A single hop shifts X by 1/4. The translated overlap is at least
cos(π n/(4W)). On a full period of the product the geometric sum gives
this value. Cutting off at either end only removes nonpositive products
where one sine is just outside its interval. Exchanging a lower and a
positive leaves X unchanged. Summing products of normalized shape
amplitudes over the directed hops that move X gives less than 6.15
by integer arithmetic. The translation increment per quartet is at most

    6.15 γ π² n²/(32 W²).

This applies to every combination of the right columns using n=2.

## 1 · Put the uppers among the same neutral places

Order all neutral places including vacancies for each charged layout.
A charge crossing a neutral place preserves their order. Thus a common
wave in these ranks leaves the charged comparison unchanged. Only
swaps of neighbouring neutral labels add price. Treat every consecutive
pair of ranks as neighbours for this upper estimate. The actual guide
omits some nonnegative terms.

Use the outer L neutral ranks at each end. They fit inside their
respective sides because at most four charges sit there. From either
end inward use

    fⱼ = 2 cos(π(j+½)/(2L+1)) / √(2L+1),      0 ≤ j < L.

This normalized mode has a free outer end and a zero just beyond the
inner end. Summing squared differences including the inner boundary
gives 2−2cos(π/(2L+1)) below b=π²/(2L+1)² by the cosine recurrence.
Set A=Σ fⱼ and Z=(1−Σ fⱼ⁴)/2 > .49.

* **N.** Put the upper in the left and right modes with normalized real
  coefficients whose sum is √2/A. Its squared amplitude sum is two.
  The price increment is below γ b.
* **P.** Let LL and RR put both uppers on one side with amplitudes
  fᵢ fⱼ/√Z for i<j. LR puts one on either side with product amplitudes.
  These supports have no direct hop between them. LR costs below 2γ b.
  For LL or RR, a hop contributes the squared difference of the two
  f values times the sum of spectator weights excluding the two sites,
  divided by Z. This gives a common upper limit γ b/.49.

To match the [two removal moments](free_sector.md) on P use the wave

    u(LL+RR)/√2 + v LR + w(LL−RR)/√2,
    v = (√12 − √(2/Z)(A²−1)u)/(2A²),     w = √(1−u²−v²).

This fixes the squared double-removal norm at twelve. Write
hⱼ=fⱼ(A−fⱼ)/√Z. The squared single-removal norm is

    ‖u h + √2 A v f‖² + w² ‖h‖².

It crosses four within [.710,.711] for L=106 and [.708,.709] for
L=223. The calculation encloses both endpoint signs with ball arithmetic.
The squared w is concave and positive at both ends. Choose any root in
the specified interval. The test recovers both moments directly from
the ordered two-upper amplitudes.

The neutral wave is the same for both charged columns. Its projections
onto each removal sector therefore preserve the charged orthogonality
and give each column its incoming weights. The targets' left charges
are disjoint from the [original pair](neutral_reach.md). The same
supplied sector reflections work without reading the line. This
prepares arbitrary mixtures and coherences in that pair.

## How much touching can hide?

The [full coherent bound](release_gap.md) charges at least .010 on N
or .005 on P above the corresponding floor per probability of **any**
failure to show a screened gap. This includes touching. It assumes
the two alternating colour tests and outer guards hold with certainty.
Divide the slack of each near trial by that coefficient to get the
opening percentages. For 236 vacancies the corresponding lower
guarantees on seeing some screened gap are 97.71% and 95.66%.

The cheap trials are ideal variational upper bounds. Using a measured
price instead requires adding its absolute uncertainty before dividing.
At the near ceilings an additional error below .000060 on N or .000008
on P would still exclude 1% touching. The earlier .006 allowance for
finite suppliers is too large for that comparison. The result concerns
the terminal survey. It neither prepares the groups freely from the
original lines nor establishes a conserved rest energy or an absolute
mass.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.separated_limit"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_separated_limit"
~~~
