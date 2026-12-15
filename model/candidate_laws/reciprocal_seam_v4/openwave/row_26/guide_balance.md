# Which local records determine the source seen by a second signal?

**For any one-mark input on these seven holders, all single sightings and all active contact prices forever still leave exactly two undetermined directions.** Two additional comparisons at count eight remove both. The observers can then predict all the first-report probabilities of a second colour. Conversely two independent settings of that second signal can supply the missing comparisons.

[Neighbour records and predictions](guide_balance.json) · [Calculation](guide_balance.py) · [Exact ranks, controls and replay](test_guide_balance.py) · [Action](edge_action.md) · [Second signal](../row_27/seven_probe.md) · [Entropy test](guide_entropy.md)

## 2a · What the holders actually compare

Use [A through G](seven_flow.md) on release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are calculated follow-ups with a repeated one-mark preparation at five, equal charge, fixed exterior at G, aligned trial identities and each holder's continuing writes including waits. The receipt carries probabilities, with no claim about sampled precision. Use equivalent unprobed copies at each terminal stop.

* A single letter means the frequency n of finding colour 2 there. A pair means its odd frequency p = 1 − 2 Pr(same colour answer), using [four shared random bases](one_visit.md). A terminal comparison on a pair does not require an exchange there at that instant.
* Begin with the seven individual frequencies at five. Keep the odd reading on every active pair just before its turn at counts five through eighteen. From six through eighteen also keep the sighting at the first endpoint of each preceding turn in the order CD, BF, DE, AB, DG, BC. The unchanged sites and the conserved total on each pair fix the other sightings. Omit the two redundant reports 9B and 10DE in the inversion.
* Add **8CD and 8BF**. The contact about to turn at eight is BC. On these extra trials the holders at CD or BF measure on their own copies and compare their answers later.

The [receipt](guide_balance.json) orders the resulting 49 numbers. They include normalization. The detector uses only individual sightings and nearest-neighbour answers. The supplied matching of the stops and the one-mark restriction matter. Additional joint statistics or a different analyser are outside the lower bound.

## Why two more comparisons are necessary and sufficient

Represent a sighting at holder i by its one-mark projector and an odd answer on ij by (eᵢ−eⱼ)(eᵢ−eⱼ)ᵀ/2. Pull each comparison back through its known prefix of turns to count five. These operators act only as coefficients for predicting other frequencies. Stack their seven diagonal entries and real and imaginary upper entries. The determinant for the 49 reports is nonzero in exact arithmetic. Consequently any terminal effect on the sector is a unique real linear combination of the 49. The supplied decoder uses the real trace pairing, which counts off-diagonal entries twice. The first 47 alone are independent.

To see why later repetitions cannot remove the ambiguity, let F run five to nine with the common phase omitted. Write P for the seven Hermitian coefficients

    I, Re F, Im F, Re F², Im F², Re F³, Im F³,

where Re V=(V+V†)/2 and Im V=(V−V†)/(2i). Use the following two variations at five.

    X = ( −12, −16, −26,    8, −16, 16,    0) · P
    Y = ( 504, −58, 812, −544, −40, 96, −208) · P

Both commute with F. Each has zero trace, and tr X²=62, tr Y²=86. Thus (I±X/16)/7 and (I±Y/16)/7 are valid preparations. Over the four stops the individual sightings and all pre-turn odd rates have zero change in both directions. Commutation repeats the equality in every sweep, including the inverse evolution to release. Yet the two added effects on X,Y give the identity matrix. The undetermined subspace is therefore precisely their span. A single additional scalar frequency cannot span both.

| Steady change (I ± M/16)/7 | Mean plus | Mean minus | What detects it at eight |
|---|---:|---:|---|
| X | 1.341592 | 1.351201 | CD |
| Y | 1.364810 | 1.327983 | BF |

These are the action's relative radians per four writes. All listed single sightings and active p values are 1/7 on every arm. The resolving comparison reads (1±1/16)/7. In particular the change in the mean phase cannot be computed from the complete list of the action's native angle derivatives.

## A short measurement for steady mixtures

If the preparation repeats after a full sweep, the seven different eigenphases imply a mixture of seven modes. The operators P span its possible changes. The ranks from **all** single sightings and six neighbouring odd rates at just one stop are 6,6,6,7 at five, six, seven and eight respectively, including normalization. At eight just B, C, CD, BF, AB and BC together with the known total suffice. This is minimal in independent scalar probabilities on the interior of that six-dimensional simplex. For the mean the measured linear rule, rounded here, is

    −0.301166 + 1.811024 n_B + 0.297137 n_C
              − 0.538114 p_CD + 2.062301 p_BF
              + 4.873173 p_AB + 3.027418 p_BC.

The full calibration uses the action modes, with no fit to the probe. The [leaf test](leaf_clock.md) can instead establish whether the input carries a single phase.

## A prediction on a second signal

C launches colour 3 at five on separate copies. E and B monitor the first hit at 7,9,11,13 with misses retained. In two programmes the tag at C receives phase 0 or π/2 at nine. Use [the specified emission, receiver questions and back reaction](../row_27/seven_probe.md). Write d₀,d₁ for the frequency of E11 first minus B13 first on each programme. On the two unscaled variations X,Y the matrix of these effects is

    ( −7   1 ) / 16
    ( −4   2 )

with determinant −10/256. Hence the two d readings can replace 8CD and 8BF on **arbitrary inputs**, keeping the other 47. In the forward direction the 49 source readings predict all ten receiver probabilities. The checks compare these predictions with direct branch propagation on pure and mixed runs. A prediction uses separate copies of the preparation. Some source measurements come later than the target event on its copy.

**Control for interpreting the effect.** Let ij mean i times the real antisymmetric matrix with +1 at (i,j) and −1 at (j,i). Define L=AD+3AG+2EF. Compare (I±L/4)/7. They have identical weights on all seven modes, including the quiet one. Individual sightings agree from zero through eight. All pre-turn prices from one through eight, all 21 prices at five, and even 8CD and 8BF agree. The mean displacement between five and seven is zero for both. Yet d₀ changes by −3/448 and d₁ by 1/448 from minus to plus. The active BC price at zero and B's sighting at nine each distinguish these preparations. Thus a calibrated frequency distribution and this motion together fail to determine the receiver records. Applying the six-number shortcut without stationarity would mistake both for uniform mixtures.

With absolute error ε on each calibrated frequency and exact settings, the numerical absolute row sums give the following error gains, rounded upward. For an error bound on the raw match probability, double it first for p.

| Decoder | Each mode weight | Mean phase | Each first-report probability |
|---|---:|---:|---:|
| Six readings, exact normalization and sweep stationarity | 21.51 | 12.61 | — |
| Full 49, arbitrary one-mark input | 449.10 | 75.78 | 6.084 |

## 2b · What this establishes for gravity

The interference response is a real prediction for the named apparatus. The contact schedule and chart are fixed. A change in signal arrival or bearing on this apparatus alone does not establish a common changing geometry or a coupling to physical stress. The [regional entropy comparison](guide_entropy.md) independently tests that source assignment. No rest-mass or horizon calibration follows here.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.guide_balance"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_guide_balance"
~~~
