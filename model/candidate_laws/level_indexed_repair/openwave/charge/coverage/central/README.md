# Which turns exclude a half charge? · OW-01, OW-12

On a whole Level 0 sphere, outlet observers 32–37 counted payments to collector 40 between marked source admissions. Across 162 grants at source 0 the alternating outlet totals were (84, 78). Source 1 gave (78, 84). Both preparations restored the ready doors. Two additive calibrations of the counts agree on one unit at source 0 and assign respectively 1 and ½ at source 1. Doubling source 1 gives 2 and 1. These are measured funding cycles. Identifying one cycle with one sharp, independently separable electric product remains a premise. On a separate exchange-symmetric cut, repeated single-pulse controls force one common value for any fixed additive six-outlet count meter across all 38 sources. The restored cycles there still admit both calibrations. [Single-pulse control](../exchanged_sources/README.md) · [Both receipts and counter calibrations](../README.md)

**A comparison that separates the calibrations.** Suppose Ada could enclose one such product on one arm of an interferometer. Three full electric turns in an independently unwrapped electron standard give phase $e^{6\pi iQ}$. For the single source-1 product, the two sharp assignments predict bright and dark respectively. The source-0 standard and doubled source-1 totals are bright on both assignments. A population mixing whole charges with mean ½ also stays bright. This comparison needs a measured coupling on the travelling product, arm selectivity, phase alignment and visibility. The funding books contain no such fringe. [Calibration and coverage conditions](../TURN.md)

The [separately addressed pair](addressed_pair/README.md) tests one practical premise on a physical Level 202 release. Six observers resolve all nine pairs of independent gate settings. Their readings persist when the two catchers are filled directly or the doors are preset. A single scalar two-path phase on each sharp product could identify the setting pair with probability at most 4/9.

The [optical deposit at D](optical_product/README.md) gives a separate timing test. P can isolate the change at D while T retains its signed reading. One of the two probe counts extends to include B with its measured exterior calibration. A physical centre turn still needs an independent test on that product.

## What the finite gauge theorem gives

Write $y=6Y$, $n=2T_3$, $d=n\bmod 2$ and let $t$ be colour triality. The proposed electric charge in electron units is $Q=(3n+y)/6$. A full electric turn combined with one colour-centre turn gives the diagonal generator $H$. Its phase is $e^{2\pi i r/6}$, where $r=2t+3d+y\bmod 6$. The following equivalences cover **all integer weights** in this representation. [Lean proof](CentralPowers.lean) · [Underlying central action](../../../../../../../Lean/Screen/Z6Descent.lean)

| Operation invisible on the addressed product | Implied reading | Distinguishing control |
|---|---|---|
| $H^3$ (order two) | $3Q$ is integral, independently of colour. This excludes every odd half. | A colour-neutral third passes. |
| $H^2$ (order three) | $2(Q+t/3)$ is integral. | A colour-neutral half passes. |
| Both | $Q+t/3$ is integral. Hence $Q$ is integral precisely at zero triality. | Two products with $Q=1/3$ and $t=0,2$ have identical electric fringes. Their ideal $H^2$ bright fractions are ¼ and 1. |

$H^3$ requires only the three electric turns because the colour factor cubes to one. Testing $H^2$ on a product of unknown triality requires an independently identified colour operation. To transfer the theorem to OW-01, establish the response on every independently isolatable product, or on a spanning preparation with the stated coverage. For the full integer statement, establish zero triality of the separated products as well. OW-12 still needs identified confined constituents whose fractional readings compose into the observed long-range charge. [Charge-spectrum hypotheses](../../../ChargeSpectrum.lean)

## Mixed products can hide the distinction

On individually addressed trials with balanced arms and calibrated unit visibility, let $C_j$ be the mean real fringe for $H^j$. The bright probability is $(1+C_j)/2$. Unit bright probability for both powers 2 and 3 forces $r=0$ on every populated weight. Away from saturation those two fringes can leave even the odd-half population undetermined. Equal mixtures of singlet residues $\{0,1\}$ and $\{3,4\}$ give identical complex fringes at both powers, with bright fractions ⅝ and ½ respectively. Only the second mixture contains a half. One additional generator turn gives ⅞ versus ⅛.

Checking the six possible residues gives the populations directly,
$$
 p_0=(1+2C_1+2C_2+C_3)/6,\qquad
 p_3=(1-2C_1+2C_2-C_3)/6.
$$
These are the integer and odd-half populations for zero triality. Finite counts estimate the fringes with uncertainty. This calculation predicts detector readings under the specified calibration. Only the outlet counts above were acquired under the repair law. [Receipt and exact arithmetic check](check.py)

Run `python3 -IBS check.py` from this directory. With the Screen modules built, run `lake env lean /absolute/path/to/CentralPowers.lean` from the repository's `Lean/` directory.
