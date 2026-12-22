# What can two new probes read at the second meeting?

**The two endpoints recover the signed angle of an earlier crossing
from the second meeting's detector answers.** The same answers violate
a bound for mixtures of independent two-level inputs to the calibrated
detectors. A third correlation checks the angle. These are predictions
for one fixed probe preparation and native detector settings.

[Calculation](second_witness.py) · [Receipt](second_witness.json) ·
[Duet](../SPEC.md). Run from the repository root with
`python -B -m model.candidate_laws.duet.openwave.second_witness`.

## 2a · Which records enter the comparison?

Use L0 with blank seams. At 0 and 1 start with loads $(1-e,1+e)$
for $e=+1,-1,0$. Start a vacancy at 5 and a double at 6, with
singles elsewhere. All reserves are 3 except 5 and 6 at 4 and, for
the blank comparison $e=0$, both 0 and 1 at 3.5. All hands are
$e_4$ except the two probes at 5 and 6. The same two calibrated
rays are supplied at opening for every value of $e$.

Match the following local lists in the ordinary lottery. Every listed
question is a load comparison with both participants ready.

1. At 0 and 1 match their first question together with setting 0.
   The opposite loads cancel and write $e$ on the seam. The blank
   has a quiet comparison instead. All three histories now have
   singles at 0 and 1 at reserve 3.5.
2. At 0 the next question is 0–6 with setting 1. At 1 the next
   question is 1–5 with setting 0. These are the first questions
   at 6 and 5, respectively. Either order counts. Both probes
   move, spending one reserve unit per edge. Now 0 and 1 have
   loads $(2,0)$ and both reserves are again 3.5.
3. At 0 and 1 match their third question together with setting 0,
   their third ready tick on these records. Score all work and
   phase answers at this strict cancellation. Every other history
   scores zero in the per-opening calculation.

The matching uses no earlier work or phase selection. A strict
first meeting can leave several phase tags and thus different
readiness probabilities for step 2. The receipt keeps each tag pair
and all nine work weights. Equal tags give identical outgoing rays
for any work pair. At step 2 the new singles at 5 and 6 are read.
Summing all their answers leaves the same two arriving probe rays
at 0 and 1 for every initial tag pair. The code checks that
factorization on each branch.

### Reading the final contact

Write $X_h=1_{\mathrm{phase}=0}-1_{\mathrm{phase}=3}$ and
$Z_h=(1_{\mathrm{work}=0}-1_{\mathrm{work}=3})/0.6$.
The observers match both copies of their last contact and form
$C_0=\mathbb E[X_0 Z_1]$, $C_1=\mathbb E[Z_0 X_1]$ and
$J=\mathbb E[X_0 X_1]$. The table conditions on the match.
The detector calculation uses every work outcome.

| Earlier $e$ | Final seam | Final reserve gain, both homes | Match probability | $C_0$ | $C_1$ | $J$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | −1 | +1 | $1.6478890\times10^{-6}$ | .758722 | 0 | 0 |
| +1 | 0 | +3 | $1.7364769\times10^{-6}$ | .729638 | +.208056 | +.151806 |
| −1 | −2 | −1 | $1.7364769\times10^{-6}$ | .729638 | −.208056 | −.151806 |

The probability of a prescribed oriented comparison before any
other pending question is $13/1200$ divided by the chance of
touching at least one pending home. For arrivals in order $(i,j)$,
use pending sets $\{0,1,5,6\}$ twice, then $\{0,1,j\}$ and
$\{0,1\}$. Multiply the four factors. Each order contributes
$1.9332589\times10^{-6}$ before readiness. All intervening proposals
avoiding those homes sum out. The code sums the two disjoint orders
with the actual branch weights and checks the receiving instrument.
Multiplying each score by the match probability gives its mean per
opening. For example $Z_0 X_1$ gives $\pm3.6128484\times10^{-7}$
on the two written seams. These are calculated probabilities on
rare histories. No frequencies have been sampled.

## 1 · Phase calibration and prediction

Use the [native phase axes](../candidate.py) with $|0\rangle=e_0$
and $|1\rangle=\phi_h e_3$, where $\phi_0=1$ and $\phi_1=i$.
The targets before the final link and joint sign are
$(|0\rangle+e^{i\alpha_h}|1\rangle)/\sqrt2$, with
$\alpha_0=0,\ \alpha_1=\pi/2$. Thus in the original basis the
targets are $(e_0+e_3)/\sqrt2$ and $(e_0-e_3)/\sqrt2$.
The probe from 5 reaches 1 and is finally read at 0. The probe
from 6 reaches 0 and is finally read at 1.

Prepare each starting ray by undoing in order the final axial turn,
the successful filter at 3.5, the probe's first turn and the
successful filter at 4. Normalize the result. Both filters are
invertible. The first probe moves cross blank edges. The calibration
uses neither the signed edge written at 0–1 nor its later work.
It is extra preparation information.

The lower numbered home gains $-1$ in load on the final comparison.
The edge therefore changes from $e$ to $e-1$. Its squared cost
changes by $1-2e$. The two disappearing load deviations release two
units, giving **net reserve gain $1+2e$**. The larger initial
probe reserves allow even the negative arm to pay this bill.

At 0 the incoming hand sees the adjoint link, at 1 the forward link.
The relative upper-to-lower angles are $+\theta e,-\theta e$
respectively, with $\theta=5/18$ from the [independent odd crossing
comparison](WORK_PHASE.md). This coupling is a rule parameter.
Put $a=\theta e,\ b=\pi/2-\theta e$. The joint sign commutes with
the filters, turns and exchange. In the above two-level frames the
amplitudes before work in order $00,01,10,11$ are

$$
 (1,e^{ib},e^{ia},-e^{i(a+b)})/2 .
$$

The [work calibration](STRICT.md) leaves the $Z$ reading unbiased
and multiplies a phase mean by
$\eta=(2+2\sqrt{22})/15$. Taking the cross terms gives

$$
 C_0=\eta\cos a,\qquad C_1=\eta\cos b=\eta\sin a,\qquad
 J=\eta^2\sin a\sin b=C_0 C_1 .
$$

Thus $\operatorname{atan2}(C_1,C_0)$ recovers the signed angle in
the supplied frame. The third correlation tests the resulting product
on the same trials. It is a check of the joint law, with no extra
fit or statistically independent sample.

### Which rivals fail?

For the stated support and trusted local detectors a product entering
the work meters has Bloch components $x_h,z_h$ with
$x_h^2+z_h^2\le1$. Cauchy–Schwarz gives

$$
 |C_0|+|C_1|\le\eta\big(|x_0 z_1|+|z_0 x_1|\big)\le\eta.
$$

Convexity extends the bound to all mixtures of products. On both
written seams the sum is .937694, above .758722. The blank saturates
this particular bound. This is a witness for the joint phase before
the two detector projections, conditional on the matched route.

* Dephasing each new probe between triplet and doublet at preparation
  erases all three correlations. The weights of the four block
  alternatives are preserved.
* Removing the final joint sign gives $C_0=C_1=0$ while **leaving
  $J$ unchanged** on this preparation. The phase product alone
  cannot distinguish that control.
* Removing the final link rotation gives $(\eta,0,0)$ on either
  written seam. Reversing it negates $C_1$ and $J$ and preserves
  $C_0$. The last two controls are calculations on altered operations
  with the recorded prices retained. The joint work probabilities
  agree in these tests.

## 2b · What travelled?

The first source hands are wholly in the upper block. Their initial
joint sign is a common phase. The fresh probes supply the coherent
references. The detector reads the earlier **signed seam record**
through their second meeting. The observed release would itself
identify the same sign at fixed incoming loads.

A classical shared gate can use the signed record and the supplied
probe settings to sample the entire joint detector table. This test
excludes the calibrated separable account above while leaving such a
gate possible. The [completed comparisons](../quantum/INSTRUMENT.md#which-correlations-can-survive-a-completed-comparison)
again leave product rays on every branch. The result establishes
no transfer of the first pair's unknown phase, no separated Bell
violation and no identification of outgoing radiation or calibrated
flight time.
