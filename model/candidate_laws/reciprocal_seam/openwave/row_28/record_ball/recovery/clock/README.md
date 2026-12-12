# Does the registered hand turn all three modular phases?

A [short central comparison](../vacuum/fast/README.md) tests the assignment of elapsed time to the colour readings. Two exact balanced intervals exclude a common linear conversion of positive integer commit counts.

**One of the existing reports requires a beat, its double and its
triple.** Even granting access to every transition on the twelve-port
clock, one running cell cannot supply all three at that duty. Multiplying
the readings of three independent copies does supply them on this report.
On a second report even the larger clock fails an exact frequency test.

This tests the proposed identification of a particular modular evolution
with a calibrated running clock. It leaves other ways of calibrating the
[continuation geometry](../README.md) open.

[Question](DESIGN.md) · [Receipt](record.json) · [Integer checks](read.py) ·
[Independent controls](test_read.py)

## The comparison at observer 0

Use a = 1597151118 and b = 1597151106 on the two Level 202 surveys.
For the three sign readings at a, let p = u + |v| and q = u − |v|.
Grant a third coherent colour z with weight one alongside p and q.
All three must be strictly positive. On independently prepared copies,
the reader would track both quadratures on z to p, p to q and z to q.
With the same chosen orientation, the three modular phase advances
at parameter σ are

    exp(iσ log(1/p)),   exp(iσ log(p/q)),   exp(iσ log(1/q)).

This follows by conjugating the three transition matrices by the
imaginary power of the diagonal reference. Its overall normalization
cancels. The logarithms give frequencies per unit of modular parameter.
They supply no reading of how much parameter has elapsed.

Reuse the following reports of the [exchange calculation](../read.py).
The first two keep half of the principal outcome after respectively
2π/3 and π/3. The last two already enter the angular and transverse
tests. All are simulated follow-ups.

| Report | p | q |
|---|---:|---:|
| First stationary half | 1/2 | 1/8 |
| Second stationary half | 1/2 | 3/8 |
| Start of angular expansion | 7/8 | 5/8 |
| Transverse | (3+√2)/24 | (3−√2)/24 |

The [archive extract](../../beat/archive.json) has one material hand
among the four addresses. It belongs to b on a different contact with
1597151107. Its exposures are 97 and 181 units of π/6 and its two
click pairs are (0,0) and (1,0). No three-colour phase history was
measured there. We give this hand the benefit of perfect transfer to a
and identical duty on every transition. The test asks what even this
larger reader could return.

## One report suffices for the cell test

A fixed linear comparison that transmits a rotating transition at every
time must have that frequency in its source. In an eigenbasis each
nonzero transfer coefficient obeys ω₁c = cω₂. For integer sampling
the same equation holds with the two one-step phase factors. See the
[finite resonance lemma](../../../../../../../../Lean/QFT/ModularClockComparison.lean#L47-L79).
This also follows by evolving just the transition observable itself.
A few isolated readings need not identify a mode.

At the first half the three frequencies are log 2 times 1, 2, 3.
Hence if the first phasor is Z, the others must be Z² and Z³ at
*any* common elapsed parameter. Use the [all-open hand](../../../../../clocks/audit.py#L199-L215)
with generator L/2. The [thirty cell seams](../../../../../../../executable_model/carrier.py#L22-L28)
give a Laplacian satisfying L(L−6I)(L²−10L+20I) = 0 by integer
multiplication. Thus its generator levels are among 0, (5−√5)/2,
3, (5+√5)/2. Give each comparison independent access to all 13
signed differences D, including zero. The actual port-zero hand
uses only one nonzero magnitude.

For n pulses and first gap d, set Z = exp(iπnd/6). For Z ≠ 1
the audit bounds from below

    min over d  max over k in {2,3}  min over e in D  dist(n(kd−e),12ℤ).

For each gap (a+b√5)/2 use a grid with denominator 2·10¹⁵ and
integer square root. Distance to 12ℤ changes by at most the input
error. Subtract that error before taking the extrema. Every nonzero
first gap gives Z ≠ 1 at these three odd counts. A zero first gap
would demand three stationary phasors and give no moving reading.

| Pulses n | Residual above, in units of π/6 | At least one complex phase mismatch exceeds |
|---:|---:|---:|
| 1 | 0.23606 | 0.07868 |
| 97 | 0.10140 | 0.03380 |
| 181 | 0.13584 | 0.04528 |

For a residual x in [0,6], the unit-circle chord is
2 sin(πx/12) ≥ x/3. If each normalized phasor has error at most ε,
the comparison of a measured phasor against Zᵏ can change by at most
(k+1)ε. The table concerns the exact cell modes with every winding
allowed. It makes no precision claim for the four archived clicks.

**Control.** Launch three independent hands on the same preparations.
For the actual gap d = (5−√5)/2, calibrated cosine and sine means give
Z. Products of two and three independent complex contrasts have means
Z² and Z³. With σ = nπd/(6 log 2), all three means agree with the
first half. This larger instrument evades the single-cell test. The
second half requires a third frequency log(8/3) in place of log 8.

## Can more modes carry every report?

Two exact results cover different kinds of clock.

**Continuous generator.** Even at one angular preparation, the two
frequencies log(8/7) and log(8/5) have a transcendental ratio. A rational
ratio contradicts unique factorization at primes 5 and 7. An algebraic
irrational ratio contradicts the
[Gelfond–Schneider theorem](https://www.math.purdue.edu/~jlipman/papers-older/%5B1966%5D%20Transcendental%20Numbers.pdf#page=55),
since raising 8/5 to that ratio gives 8/7. Eigenvalues and gaps of a
finite matrix with algebraic entries are algebraic. No common nonzero
rate therefore works for that exact flow, even allowing a new rate at
this preparation. This covers finite sums of independent cell and
exchange generators sharing one exposure unit. The gap ratio also
excludes matching their integer π/6 pulses since winding adds multiples
of 12 to the gaps in exposure units.

**Sampled evolution.** Require one common nonzero real σ per standard
tick across the last three reports. Allow a different choice of modes
at each report. Suppose every available phase has the form

    A exp(i(πα√5 + β)),    A algebraic and nonzero,   α, β rational.

This includes all finite products and inverses of the following.

* Integer π/6 pulses of the cell hand and the colour exchange. The rational
  multiple of π contributes a root of unity.
* Eigenmodes of the [free face step](../../../../../SPEC.md#electric-seams)
  on electric and magnetic amplitudes. The finite matrix is rational
  since h = 1/3 and the face weights are rational.
* The [local electric factor](../../../../../SPEC.md#declared-construction)
  exp(−ihE²/(2κ)) on integer fluxes at κ = 18. This contributes a
  rational angle. It is common to unchanged charges on this colour test.

Use the five log weights

    y = (log 2, log(8/3), log(8/7), log(8/5), log(24/(3+√2))).

They are rationally independent. The first four separate at primes
3, 7, 5 and 2. No nonzero integer power of the fifth **argument** is
rational since its positive quadratic conjugate differs. If the phases
exp(iσyⱼ) were all available, choose three independent integer vectors
annihilating both rows (αⱼ) and (βⱼ). Such vectors exist by rational
elimination on two rows and five columns. Their dot products with y
give three rationally independent real numbers w₁,w₂,w₃. All exp(wⱼ)
are algebraic by construction. Multiplying the proposed phases to the
same integer powers implies all exp(iσwⱼ) are algebraic too. This
contradicts the [six exponentials theorem](https://mathworld.wolfram.com/SixExponentialsTheorem.html)
on the two independent numbers 1,iσ and the three independent wⱼ.

The last proof covers arbitrary windings and product readings in the
stated class. It yields no finite tolerance. It does not cover general
interacting clocks, arbitrary nonlinear decoders, or independently
programmed durations. It makes no claim about all of the quantized
field. A transfer would still have to relate the phase history to
proper time on the same records. Neither the report weights nor the
[record count](../../../../../CLOCKS.md) determine that calibration.

## Replay

The program replays the continuation and hand receipts for release
`20261203-electric-seams-v1`. The Level 202 radius-7,904 manifest SHA-256
is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The proof uses the exact weights of the specified preparations. The
code compares these with the printed sign means, verifies the cell
polynomial and phase bounds, and tests the product control. The two
transcendence results above are mathematical arguments. Run from the
research root.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/clock
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.clock
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
~~~
