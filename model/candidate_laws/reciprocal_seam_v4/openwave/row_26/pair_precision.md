# How precise must the signed comparisons be?

**The outer and inner changes separate on all three reconstructed moments if each input probability is accurate to 7.45 × 10⁻⁸.** One direct comparison can tell these two preparations apart at much lower precision. It cannot reconstruct their spatial profiles.

[Experiment](pair_ruler.md) · [Recorded readings](pair_ruler.json) · [Rational checks](test_pair_precision.py)

## 2a · Short control

Use 288–291–290–481–483–480 on the [same Level 4 guide](six_radii.md) at mixture step t=1/128 from I/729. At release ask 290 and 481 for X positive and the other four for colour 1. Require all six reports. The probability is 1/729 on outer, **1/729−1/1536** on inner, and 1/729+1/1536 on even inner. The difference comes from half the change in the real coherence between the two marker positions. All single-holder frequencies coincide.

Absolute error ε<1/3072 per probability separates the two nominal readings for outer and inner. With a separately measured uniform reference subtracted on **each** arm, ε<1/6144 suffices. Middle also gives 1/729. This test distinguishes specified alternatives only.

## From raw probabilities to profiles

Assume absolute error at most ε on **each** input probability, including blank, reference and each individual signed outcome on fresh trials. Add worst-case errors even between independent arms. Keep the stated preparation class, mixture step, continuing record counts, phase axes and overall charge normalization fixed. The following allowances apply for 0≤ε≤7.45 × 10⁻⁸.

* **Contact.** Compute h as twice the probability of agreeing signs minus one. Its error is at most 2ε, inside the [pairing margin](pair_increment.md). In (1−h(A,X))/(1−h(A,B)) the true ratio is 1/2 and the denominator at least 2/3. Thus the error in sin²g is at most 3ε/(2/3−2ε). With the [orientation fixed](pair_sign.md), take angle error γ=asin(6ε/(2/3−2ε))/2 for g and the rotating phase β. The signed test itself separates the two senses since the registered mean magnitude is at least 1/6 and its positive and negative probabilities each cost ε.
* **Impulse.** For each sender calibrate b=1/243 by [the all-1 blank](../row_27/local_wave.md). Each quadrature divides a difference of four signed-outcome probabilities by 2b. The true magnitude is at most one, so the error is at most 3ε/(b−ε) including the blank. Each complex six-entry row has norm one and error at most u=3√12 ε/(b−ε). Independently, changing the common turn by γ costs at most 2γ in operator norm per layer on one marker. Thus the predicted and measured rows through eight continuing records differ by at most 16γ+u under this model.
* **Input.** Denote the signed one-marker change **per unit t** by R. Its diagonal is zero by preparation. In each X,X or Y,X comparison take half the sum of the four signed trial-minus-reference probabilities. This costs 4ε per quadrature before division by t. The Hermitian error has norm at most bᵣ=5·4√2 ε/t by the absolute row sums. Every nonzero R has norm 1/6. In each row outer and middle have two entries −1/12, inner one entry −1/6 and even inner one entry +1/6. The uniform vector attains the row bound in each case.

For the [local charge](pair_ruler.py), remove the common rotating phase from each impulse row. The two time differences then expand into four products of rows against R, each with one remaining phase exp(±iβ). Each product costs at most (1+u)² bᵣ for the input matrix and (2u+u²+γ)/6 for the rows and phase at true R. Thus the error per holder is at most

    E = 4√2 [(1+u)² bᵣ + (2u+u²+γ)/6].

At radius index j the [ticket weights](six_radii.md#three-regional-responses) are multiplied by j/4. Their resulting sums are 9, 66, 219. Multiply E by these factors separately.

| Reading per unit t | Outer | Inner | Error per arm at ε=10⁻⁸ |
|---|---:|---:|---:|
| At 288 | 1/6 | 0 | <.000253 |
| First moment | .75 | 1.5 | <.00228 |
| Second moment | 7.25 | 7.5 | <.0167 |
| Third moment | 27.75 | 17.5 | <.0553 |

The second moment has the least margin. Twice its allowance stays below .25 at ε=7.45 × 10⁻⁸. At 7.5 × 10⁻⁸ this particular budget no longer certifies separation there. These are sufficient detector specifications. No trial count, achieved precision, physical length calibration or confidence level is inferred.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair_precision"
~~~
