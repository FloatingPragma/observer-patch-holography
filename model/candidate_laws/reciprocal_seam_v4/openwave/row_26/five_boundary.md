# Can the boundary detect a change at the middle?

**On five occupied holders the two ends can see different interior scores
only if they collect enough information.** There are periodic preparations
0.1 apart in the central score with exactly the same answers to every
single-stop question confined to either wall pair or to the two endpoints.
Two active tag comparisons and one wall reading recover the score.
Simply adding the three binary entropies fails a stationarity test.

[Checks](test_five_boundary.py) · [Ordered reference](five_reference.md) ·
[Wall prices](five_price.md) · [Tag measurements](../row_27/five_history.py) ·
[Exact coefficients](../row_27/five_signal.py)

## 2a · Observers and preparations

Use [152–288–291–290–153](five_chart.md) as 0…4, just after 23.
Count continuing records including waits, repeating 12,01,34,23.
Level 2, seed 2026120113, release `20261203-electric-seams-v1`, manifest
SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`.
These are finite calculations on the same exterior. Use fresh equivalent
copies for different questions. Keep the four mode projectors, uniform
component and common frame choices of the ordered reference. Change
only their five mixture weights. Preparation labels stay unread.

Let P denote the odd projector of a pair. At the chosen start write p for
the common odd rate on 12 and 23, h for 13 and a for the alternating
three-colour probability. The interior score is Q, the mean of
P₁₂+2T₁₂†P₂₃T₁₂. At the reference the entropy derivative of the 27
labels on 123 is β dQ, β=2 ln(2)/3. The same holds for the full
triple's von Neumann entropy there. The reference construction allows
independent small changes of p,h,Q,a.

## 1 · Keeping all three pairs unchanged

The [reflection identity](five_reference.md) gives equality of the
incoming 12 and 23 rates. The four successive active rates are p,w,w,p.
Indeed T₁₂T₃₄ on the preparation gives its reflection. Its 01 rate is
therefore the initial 34 rate, and 34 can be left out when computing
the new 01 rate. The initial 34 rate itself survives these turns.
The four-count period and the final 23 turn, disjoint from 01, give
the same 01 rate at the initial stop. Thus both wall rates are w
throughout. The [seven-price identity](five_price.md) reduces to

    Q = p − w + p + 2w = 2p + w.

For the two endpoints 04 there are only two possible odd rates. The
initial rate e persists through 12. Call the rate just after 01 e₂.
The following 34 restores e, since the final 23 cannot affect 04.
On **each** listed pair a common rotation makes the pair marginal
uniform in the symmetric and antisymmetric sectors. The [finite
frame average](five_reference.md) has the needed two-site moments
throughout, as all colour permutations preserve inventory. A pair's
odd rate therefore fixes the entire law of any measurement confined
to it.

Make one column per mixture component with entries (1,p,w,e,e₂).
The [384-bit check](test_five_boundary.py) bounds the absolute determinant
between .01058 and .01059. Solve for the weight change that gives
(0,1/2,0,0,0) in those coordinates. In reference order it is approximately

    (.97295706, .14965373, −.47590272, .25541148, −.90211954).

Use the exact solution times t, |t|≤1/20. All five probabilities exceed
.016. Then ΔQ=t while w=.09140126, e=.16580850 and e₂=.12753902 stay
fixed to the shown rounding. The independent numerical check compares
the full 9 by 9 matrices at all four stops. This excludes extracting
the change from any collection of these separate pair distributions.
The conclusion does not cover a joint experiment on both walls together,
an earlier intervention on the same trial, or a history of repeated
measurements on one copy.

## Active measurements recover the missing comparison

On another copy at the chosen start replace both ends, one with a
uniformly drawn tag from the four common three-colour bases, the other
with a uniform independent blank. Let r₆ be the probability of a terminal
match to the tag at 152 after six visits with 153 sending. Reverse on
fresh copies and read r₁₁ at 153 after eleven. The [exact
effects](../row_27/five_signal.py) give

    r₆  = 7/24    + p/4     + 3h/64  − Q/64,
    r₁₁ = 113/384 + 31p/256 + 5h/128 + 7Q/256.

Read w=3−4r from the [repeat probability](five_price.md) at either
wall on a fresh copy. Eliminating h and p predicts

    5Q = 256 (5r₆ − 6r₁₁ + 59/192) + 67w.

The three probabilities require independent calibration. All three
are needed **within this menu**. Without the wall the two tag readings
can be held fixed by changing p,h because their coefficient minor is
nonzero. With the wall and only one tag, change p to keep w fixed and
use h to keep the tag fixed. The [end detector](five_ends.md)
offers a different menu. On the otherwise invisible family r₆ changes
by more than .0108 between t=−.05 and +.05. Absolute error ε per
probability costs at most 616.8ε on Q. Taking ε below .00008 on both
arms resolves the score contrast. This is a required precision on the
calculated probabilities.

## 2b · Which entropy readings fail?

Consider the binary entropies of each wall repeat, each endpoint
common-basis equality, and both earliest active matches. At the reference
**no differentiable nondecreasing function of these separate entropies**
can supply a contribution cancelling β dQ for all the following
[stationary variations](../row_27/five_history.py).

1. Vary only a. The two endpoint odd rates have slopes +3.84802 and
   +4.07159 to the shown precision. Both equality probabilities
   (1−e)/2 and (1−e₂)/2 lie below half, so both entropies decrease.
   All other listed probabilities stay fixed. Since dQ=0, cancellation
   forces zero sensitivity to both endpoint entropies.
2. Vary only h. Each active match probability lies between .34 and .36.
   Their positive h coefficients increase both entropies. The wall
   stays fixed. This forces zero sensitivity to both active entropies.
3. Vary only Q. Now dw=dQ and the wall repeat rate r=(3−w)/4 exceeds
   half. Its entropy slope per unit Q is ln(r/(1−r))/4, between .24
   and .25 nats. It has the **same** sign as the interior slope.

This tests a specified class of entropy readings. Signed contrasts,
joint records, and changing what is pooled before taking entropy can
give different answers. In particular the [three flags](five_ends.md)
give a calibrated cancellation. No independent proper volume is fixed
by this calculation. Applying fixed-volume stationarity to any of
these directions requires identifying the region and its volume
constraint independently.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_five_boundary"
```
