# Eight local charge reports predict a later joint detection

**Any eight of twelve holders suffice, in the stated calibration, to distinguish arbitrary mixtures and coherent combinations of the six prepared launches.** Each reports one bit at count 12. Seven holders cannot do this at one stop with this detector. The information is in the distribution over repeated launches. A single list of eight answers will not identify an unknown launch.

[Calculation](reader.py) · [Calibration bank and two examples](reader.json) · [Independent checks](test_reader.py) · [Free separation](escape.md) · [Work on the same release](work.md)

## The comparison

Use the [exact same preparations, local counts and visits](escape.md#one-launch-and-one-release) as in the free separation experiment on the twelve named Level 202 holders. The receipt checks the wiring and manifest `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` of `20261203-electric-seams-v1`, radius 7,904. The following are simulated follow-ups. Each holder obtains the signed charge by summing the outward electric readings and asks whether it is −1 in units of e. Keep *every* trial, including those with no negative answers in the selected set. There are exactly two lowers on the whole path. No phase comparison, sharing of colour names or resolution of the two zero-charge alternatives is needed at readout.

At count 12 the eight holders record zero, one or two locations of the negative answer. This gives 1 + 8 + 28 = 37 bins. During calibration take the six individual launches and each normalized pair with relative phase 1 or i. These 36 input projectors span all Hermitian comparisons on the six launch amplitudes, since their differences from the corresponding diagonal mixtures give every real and imaginary off-diagonal comparison. The preparation must retain these phases. A leaked copy of the launch index defeats the test.

Let T be the 37 by 36 array of bin frequencies. Its columns are the 36 calibration experiments. The receipt gives the complete pair frequencies in units of 10⁻¹⁰ in lexicographic order. To obtain any T, replace each pair by its intersection with the eight and pool the frequencies. The output rows list the empty set first, then singletons and pairs in order. No assumption that unseen holders are empty is involved.

## Why eight is minimal for this question

For every one of the 495 sets the code produces a rational left inverse candidate R. With maximum absolute row-sum norm, integer arithmetic verifies

    ‖I − RT‖∞ < .001,      ‖R‖∞ ≤ 1,500,000.

If every **merged** calibration entry is accurate to 10⁻⁸ including simulation, rounding and apparatus errors, the first bound becomes at most .001 + 1,500,000 × 36 × 10⁻⁸ < 1. Thus every such T is injective. An error budget per complete pair prior to merging has to allow up to six errors in one output bin. On the selected set (0,2,5,6,7,8,10,11) the inverse norm is at most 11,100, permitting 10⁻⁶ per merged entry. The choice followed an exploratory comparison of apertures. An inverse can amplify noise strongly. These conditional rank bounds assume that resolution can be achieved.

Seven holders give at most 29 bins. The linear map from 36 Hermitian coordinates must then have a nonzero kernel on which the trace vanishes by normalization. Small opposite perturbations of the uniform mixture in this direction are distinct physical mixtures with identical readings. This proves minimality only for one fixed set reporting the same binary question at one common stop, with all mixtures admitted. Additional stops, other local settings or restricted sources can change the answer.

## A direct prediction that avoids reconstructing every input

Use the selected eight. At count 20 on other copies ask for both vacancies, minimum electric price and both alternating colours as in [the joint detector](escape.md). Let f be its 36 calibrated probabilities. Find 37 weights w with w T ≈ f. Their sum of absolute values is below .51, even though generic launch inversion is poorly conditioned. To estimate the late probability on an unknown repeated preparation just average w of the bin recorded at count 12.

The code checks residual below 10⁻¹⁰ per rounded calibration column. The target's rounding contributes at most ½ × 10⁻¹². Pooling up to six rounded input probabilities adds at most .51 × 3 × 10⁻¹⁰. With these rounding allowances alone the maximum column error is 2.535 × 10⁻¹⁰. The operator error is at most (1 + 10√2) times this by [polarization](escape.md#how-36-binary-frequencies-suffice), below 3.84 × 10⁻⁹ uniformly. Further absolute calibration errors ε on each merged bin and δ on each later probability add at most (1 + 10√2)(.51 ε + δ). A further independent bin error ε′ in an unknown sample adds at most .51 ε′.

For example use the two orthogonal inputs (N left ± P left)/√2. Their sharp charge probabilities at release agree. A record of which class occurred removes the relative sign. At count 12 a ninth holder, index 3, can independently check the predicted frequency of its own negative answer on these same copies. It was omitted from the inference, and present during the full calibration.

| Launch | Ninth holder at count 12 | Inferred joint passes per million at 20 | Direct calculation |
|---|---:|---:|---:|
| Plus | .059662 | 186.064 | 186.064 |
| Minus | .059397 | 154.997 | 154.997 |
| Class copied | .059529 | 170.531 | 170.531 |

The other preparations used to calibrate the late measurement are supplied. The table tests a linear prediction on two additional inputs under the same operation. It does not independently validate the operation against archived time series. A failure of the ninth answer on a new sample would challenge the shared launch and instrument assumptions. Do not discard trials on the basis of that answer.

The practical cost can be large. With fixed calibrated weights spanning .092666, independent copies and no systematic error, Hoeffding's bound and a union bound give simultaneous absolute error ≤10⁻⁵ with at least 99% coverage for the two signed estimates at 258 million launches **each**. This sufficient count excludes calibration shots. It is neither a lower bound nor a claim of data collected.

## What this adds to the row tests

The surviving relative sign can be tested using only sharp local charges at readout. The same calibration gives a linear prediction for any other separately calibrated comparison on the six-dimensional launch family, including the signed range profile and the generator changes. This is ensemble reconstruction. It does not by itself recover a private quantum input in one trial, certify uninterrupted binding or identify the bodies. A constant rest price per conserved stock changes none of these probabilities.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.reader"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_reader"
~~~

The tests check the complete linear effect using independent complex coordinates, the ninth prediction and two deficient controls. Add `--mounted` to the first command to check the external release.
