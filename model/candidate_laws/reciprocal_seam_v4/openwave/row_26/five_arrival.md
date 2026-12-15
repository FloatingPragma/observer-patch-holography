# What reaches the opposite end of the occupied guide?

**The three-direction comparison survives propagation through five occupied holders.** The first signed response arrives after six continuing counts in one direction and eleven in the other. On each of the seven preparations, one gain per direction accounts for the measured changes in strength. After that calibration the observers recover the same orientation in reverse. A receiver reset also changes the strength with the entire central triple left unchanged. This prevents inferring its weight from signal strength alone.

[Calculated pass probabilities](five_arrival.json) · [Propagation](five_arrival.py) · [Held angular readings](test_five_arrival.py) · [Single contacts](test_five_reference.py) · [Source on the same preparation](five_reference.md)

## 2a · A message between observers 152 and 153

Use the [registered chart](five_chart.md) 152–288–291–290–153, numbered 0…4. Level 2, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. Supply equivalent trials, a matched start after 23, complete continuing records, port preparations and terminal filters. This is a calculated follow-up. All five holders carry equal-charge colours. The [ordered comparison](five_reference.md) and the following probes use **different copies of the same preparation**. A message replaces one end colour and can disturb correlations. No measurement occurs between the tag and the terminal filter.

Include a uniform choice of the same colour shift and phase XʳZˢ on all five holders, r,s=0,1,2. X adds one modulo three and Z has diagonal exp(2πij/3). Keep the settings independent of the later tag. These rotations commute with the exchanges and leave the ordered triple reference invariant. The pooled pointer on 1 and 3 commutes as a channel with this averaging, since a common shift only relabels the blocks. Every one-holder marginal before the tag is I/3. The dephased and endpoint reset controls have this property too.

* Observer 152 uses ports 0,1,4 and observer 153 uses 5,8,9. For each launch setting m, the sender replaces its colour by the positive port ray Pₘ or its complex conjugate. The receiver measures pass at Pₚ or its conjugate on separate trials. Record the difference between the two filter probabilities, then subtract the two launch answers, positive minus conjugate. This defines Cₘₚ.
* Compare the first accessible count with the immediately preceding count on separate trials. Count from the agreed local start, including waits. The tag is a local choice at that start. No prearranged preparation can depend on that choice. Index the [table](five_arrival.json) by background, sender site, earlier or first count, launch setting, filter setting, launch polarity and filter polarity. Divide by 10¹¹.
* At the chosen start, visits repeat 12,01,34,23. A choice at 4 can affect 0 through contacts at counts 3,4,5,6. The reverse uses 2,5,8,11. A terminal effect pulled back across a visit can only acquire the active partner of a holder already in its support. Before these counts the sender lies outside that support. This argument allows prior correlations and requires unconditioned local detection. The computed signals attain both bounds.

| Background | 153 → 152 at six | 152 → 153 at eleven |
|---|---:|---:|
| Ordered reference | .05413967 | .05413967 |
| Sum at 288 and 290 | .11205528 | .11709494 |
| Difference at 288 and 290 | .09911854 | .10387431 |
| Dephased pointer | .08962280 | .09803071 |
| Reference with 152 reset | .06360120 | .05413967 |
| Reference with 153 reset | .05413967 | .04632070 |
| Uniform independent colours | .12500000 | .12500000 |

Every entry gives the magnitude of the directional gain below. A uniform background halves the signed colour difference at each crossing. Four such transfers give 1/16 times the initial two-polarity contrast of 2. In the chosen frames every absolute matrix entry at arrival exceeds .020. At the preceding count both launches have equal pass rates. If every raw rate has error at most ε, a contrast costs at most 4ε and a comparison to that preceding count at most 8ε. Thus ε below .0025 preserves the sign of each predicted change between these counts. Calibration of angular changes needs its own tighter error analysis. These are predicted probabilities with numerical rounding, with no sampling claim.

## How the directional test can fail

Let A be the sender's local Gram matrix and B the receiver's, exchanging roles on reversal. Measure them locally as in the [chart](five_chart.md). For the first row c of C estimate λ=√(c B⁻¹ cᵀ). A single gain and an orthogonal correspondence require

    C B⁻¹ Cᵀ = λ² A.

The first two rows fix the projection of the third onto their span in this metric. The local third length fixes the remaining component up to reflection. Use the entry with the largest predicted separation to choose the sign. The two remaining entries are held back. On the rounded data they agree within 2×10⁻¹⁰. With each direction's gain determined separately, the reverse normalized matrix agrees with the transpose to 10⁻⁹. The positive gain convention absorbs an overall sign into the frame choice. Flipping the sign of one reading fails the matrix identity. The independently calibrated port directions also predict each normalized matrix. Both sets of three local axes recover the [same displacement Gram matrix](five_chart.md#2b--what-the-port-chart-constrains). These are tests in the finite set of port orientations, on this path.

A separate single-contact test makes the limitation clear. On fresh copies just before any turn, apply the same pair of launch replacements. With receiver marginal σ, signed operators Jₘ=Pₘ−conj(Pₘ) and Gₘₚ=tr(JₘJₚ)/2, the native detector gives

    Cₘₚ = Gₘₚ + i tr(σ [Jₚ,Jₘ])/2.

This follows by tracing out the sender after the partial swap. The second term vanishes for the pooled reference. Interchanging the two **settings** at a fixed receiver and averaging removes it even for a polarized input. With exchange angle θ this symmetric comparison gives 2 sin²θ G. A wait gives zero and a halved angle gives a factor 1−1/√2. The [checks](test_five_reference.py) use these as controls. This single-link ruler is insensitive to changes in the source under precisely these conditions. Propagation across the guide tests the separate question of what survives when no intermediate colour is replaced.

## 2b · What the controls decide about gravity

The first possible influence counts for starting contacts 12,01,34,23 are respectively (6,11), (5,10), (4,13), (7,12), with 153 sending first in each pair. The difference is already present on the uniform control. Changing the comparison at 288 and 290 changes the gain, with the same onsets and normalized angular map in these trials.

Resetting **only the receiver** to an independent uniform colour preserves its initial marginal, every initial comparison on 288–291–290 and the ordered score. It changes the receiver's correlations with the rest and changes the gain. Randomizing whether to reset gives a continuous range at the same interior score. Resetting the sender just before the replacement has no effect. A theory predicting attenuation from that interior alone therefore fails on this family. This does not determine whether two such preparations have the same physical geometry. Neither the transfer amplitude nor the scheduling asymmetry measures a gravitational delay. An independent boundary and clock calibration remains necessary.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$p.five_arrival"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_five_arrival" "$p.test_five_reference"
~~~
