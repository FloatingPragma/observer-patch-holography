# When do the two end observers see an entropy balance?

**Visit 22 is the first opportunity with this detector.** Earlier
matches allow an interior change that increases every informative
binary entropy. At 22, four distinct times suffice for the stationary
family. Five times give an exact finite comparison for **any** initial
triple. The detector compares a sent colour with the received one and
never asks for the interior score.

[Proof and tests](test_five_timing.py) · [Pass frequencies](../row_27/five_history.json) ·
[Exact effects](../row_27/five_signal.py) · [Earlier wall test](five_boundary.md) ·
[Alternative six-visit instrument](five_ends.md)

## 2a · What 152 and 153 compare

Use [152–288–291–290–153](five_chart.md) as 0…4, level 2,
seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256
`1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`.
Keep the [same occupied preparation](five_reference.md), exterior and
matched start just after 23. Count continuing records including waits
in the repeating order 12,01,34,23. Use fresh copies for different
stops. These are calculated follow-ups with supplied preparation,
alignment and calibrated measurements.

Replace the sender's colour with one of the twelve rays in the four
common bases uniformly. Replace the receiver's colour with an
independent uniform blank. Both earlier end correlations are discarded.
Let the whole guide evolve without intermediate observation. At the
chosen count test the **same** ray at the receiver. Keep the timing,
direction and binary result. Pool all tags within that direction and
time. No trial is selected by its outcome. Use the calibrated pass
probability r for each timing. Uncorrected changes of detector gain
can change the following result.

At the chosen start let L,R,h be the odd rates on 12,23,13, Q the
ordered score mean on 123 and a the alternating probability. Let H
be the entropy in nats of the [27 interior labels](five_reference.md).
At the reference, their probabilities are proportional to exp(−βq)
with β=2 ln(2)/3. Write b(r) for the binary entropy. The table gives
coefficients K for the sum of **separate** entropies Σ Kᵢ b(rᵢ).

| Visit | Sender | Reference r | Arbitrary triples | L=R only |
|---:|---:|---:|---:|---:|
| 6 | 153 | .354534 | 16.869072 | 14.288342 |
| 10 | 153 | .569807 | 49.261852 | 45.231102 |
| 14 | 153 | .685098 | .771645 | 0 |
| 19 | 152 | .675271 | 2.973134 | 4.170911 |
| 22 | 153 | .569849 | 21.346569 | 20.829155 |

One can choose the visits with probabilities proportional to K and
keep the visit label. Then Σ Kᵢ b(rᵢ) is the total coefficient times the
entropy of the bit conditional on the visit. The coefficients were
derived for balance and held fixed across all changes of preparation.

## 1 · The shortest window and a finite identity

Each rate is affine in (L,R,h,Q,a). Write its row of slopes as Mᵢ.
The [permutation calculation](../row_27/five_signal.py) and the
[independent propagation](../row_27/test_five_signal.py) give these
rows on the full interior algebra. Merge the first two columns when
L=R. The [periodic family](five_reference.md) allows independent small
variations in (p,h,Q,a), p=L=R, through the reference.

Take (dp,dh,dQ,da)=(0,1,1,−2) times a sufficiently small positive step.
Before 22 the informative visits are 6,10,11,14,15,18,19, in time order.
Their exact rate slopes are

    1/32, −15/1024, 17/256, −6073/16384, −103/4096,
    −43909/262144, −18193/65536.

Every rate moves towards 1/2 from its reference value. Earlier blanks
are constant and repeated readings before the next receiver contact
give the same probabilities. Thus every nonnegative sum of these
entropy slopes is nonnegative while dH=β dQ is positive. This lower
bound uses the specified common start and binary detector. The
[wall comparison](five_boundary.md) and the [two end tags](five_ends.md)
retain different records.

At the times in either column with positive coefficients, let M be
the corresponding square matrix of rows. Put ℓᵢ=ln((1−rᵢ₀)/rᵢ₀) at
the reference. The exact rule for the displayed numbers is

    Mᵀ v = −e_Q,       Kᵢ = β vᵢ / ℓᵢ.

The solution v is rational. Each K is positive. For a finite change
from the reference, let D denote the relative entropy of the new
interior distribution against the reference, and Dᵢ the corresponding
binary relative entropies. Subtracting cross entropies gives

    ΔQ = −Σ vᵢ Δrᵢ,
    ΔH + Σ Kᵢ Δb(rᵢ) = −D − Σ Kᵢ Dᵢ ≤ 0.

This proves stationarity at first order in every allowed direction,
since the reference distributions have full support. The same argument
holds for the triple's von Neumann entropy and quantum relative entropy
using its full Gibbs reference. It need not equal the measured label
entropy at finite displacement.

**Minimum total coefficient within this menu.** Among nonnegative
weights on these binary entropies through visit 31, the totals
91.222272 and 84.519510 are separately minimal on their stated
domains. Solve M y = (1/ℓᵢ) on the selected rows. Each used row has
ℓᵢ Mᵢ y = 1 and each unused informative row gives less than .93 by the
[192-bit interval check](test_five_timing.py). Multiplying any proposed
first-order identity by y gives Σ Kᵢ ≥ −β y_Q. The displayed solution
attains equality. Strict slack off the selected rows and invertibility
on them force this minimizing choice, ignoring duplicate times with
the same rate. This optimizes the sum of gains only.

## Held comparison and area control

With arbitrary triples, use the first four selected match rates and
the [independent seven-visit prices](five_price.md) to predict r₂₂ from
the first identity. Relative to .569848919 at the reference, raising
Q by 1/64 alone gives .568785632. Raising a by 1/128 alone gives
.568634420, even though Q is unchanged. The other timings compensate
in the score comparison. Using the 27 labels to supply Q, the held
rates agree within 6×10⁻¹² on all twelve deposited preparations.
With an exact reference and absolute error ε on each measured rate
and price repeat, the price estimate costs 20ε on Q and the predicted
match rate costs less than 6ε. Add ε for the direct comparison.

**2b · Interpretation.** Replace half the bits independently by fair
coins after the readings. The recorded rates become 1/4+rᵢ/2.
Recalibrating the same five settings still gives the finite identity,
now with coefficients summing to **368.312668**. No source or spatial
comparison changed. A physical identification must independently
associate these records with a region and predict the same boundary
change at fixed proper volume under both detector calibrations.
Agreement after choosing entropy weights alone cannot determine the
area coefficient or the gravitational coupling.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_five_timing.py
```
