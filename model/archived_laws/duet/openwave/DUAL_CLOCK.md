# Two frequencies on one returning sign

**Observer 1 can distinguish sixteen ticks from sixteen ticks plus
one full period of the slower beat.** After four trips the predicted
chance of phase answer 0 is .230285. Adding that period would give
.289416 on the same detector. Both comparisons use the same prices,
attenuation and link history. The faster beat removes the ambiguity.

More generally, the two exact phase readings fix a common elapsed
time **in material ticks**, if one real elapsed time governs both
calibrated transitions. This includes a distribution of possible
times. The proof uses the exact law. A detector with finite precision
needs a separate bound on late repetitions.

[Calculation](dual_clock.py) · [Receipt](dual_clock.json) ·
[Duet](../SPEC.md). From the repository root run
<code>python -B -m model.candidate_laws.duet.openwave.dual_clock</code>.
These are predictions for selected histories. No sample of the rare
events is claimed.

## 2a · Read two phases through a single detector

Use the [four-question comparison](CENTRAL.md) with no preparatory
holds. On L0 put a vacancy at 0, a double at 2 and singles elsewhere.
Use blank edges and reserves 3.5 at 0, 1, 2, 4 and 6 and 3 elsewhere.
Give 1 the upper ray $e_4$, the vacancy the usual opening hand
and all remaining homes $e_3$. In the score basis the vacancy then
has three nonzero components, on levels 0, 1 and 3.

Match $k=0,1,2,4$ repetitions of one of these two lists at 0 and 1.
Require both ready on each question. Each home records four ticks per
block, and the vacancy's hand also receives four ready answers.

* **Moving** uses load choices 0, 1, 1, 0 on 0–1. The vacancy stays
  at 0, moves to 1, stays there and returns. On each passage the new
  single has phase tag 4 with certainty. Sum its work labels.
* **Stationary** uses reserve choices 0, 1, 0, 1. A half is paid
  and returned twice. The vacancy never moves in these four questions.

Both restore the classical ledger and the spectator ray. In the moving
case the first two ticks of the vacancy are read at 0 and the last two
at 1. The four port turns commute with the score filters and cancel.
The only link correction comes on return. The block is diagonal,
so the same three levels suffice at each complete return. Inside
a trip other components may be present.

### What happens next

Use the following five questions in their common order. Each successive
contact shares a participant with the preceding one. Keep each home's
questions through the last listed contact at that home.

1. A 0–1 load question with choice 0 has 0 ready and 1 waiting.
2. A ready hold at 0 uses port $p$. Its partner is 6, 1 or 4 for
   ports 0, 1 or 5. Both endpoints answer ready on this and all
   subsequent questions.
3. A ready hold on 0–1 follows. Both holds use choice 0.
4. The 1–2 question with choice 1 brings the double to 1.
5. A 0–1 question with choice $b$ cancels the pair. Home 1 keeps
   work label 1 and reads the five phase probabilities. Sum every
   other work and phase outcome.

At 1 the final question is tick $4k+3$ for ports 0 and 5, or
$4k+4$ for port 1. The detector destroys the signed excitation.
Two phases are inferred from the distribution of repeated answers.
The [lone sign](CARRIED_CURRENT.md) offers no such upper fringe
without a later mixing detector.

| Port $p$ | Choice $b$ | Phase tags used to infer the input |
|---:|---:|---|
| 0 | 0 | 0, 1 |
| 1 | 0 | 3, 4 |
| 5 | 0 | 0, 2 |
| 5 | 1 | 0, 1, 3 |

For every tag take the probability of the **entire** record, zero on
a miss. Divide out only the probability of the requested proposals,
computed from the [pending participants](CURRENT.md#matching-the-local-records).
This leaves all readiness and work probabilities in the answers.
Dividing by the success probability separately at each setting would
change the linear measurement. The receipt includes the proposal
factors and all twenty adjusted answers for each history.

## 1 · Calibrate and check the measurement

Repeat just the final five questions on nine reference preparations
at 0. Use each of the three occupied levels in turn, then
$(e_i+e_j)/\sqrt2$ and $(e_i+i e_j)/\sqrt2$ for each $i<j$ in that
set. These are supplied rays with a fixed relative phase convention.
Let $H$ map the input's three populations and the real and imaginary
parts of $2\rho_{ji}$ to the nine selected answers. The first three
columns are the sharp readings. Each later column is the reading on
its superposition minus the mean on the corresponding sharp inputs.
No frequency estimate enters this inversion.

After a complete block the same measurement applies. The new single
at 1 is again $e_4$, the double is still upper, and the receiving
effects depend only on the restored records and the input at 0.
In particular the omitted tags on the other hands sum to one.
The inferred $\rho$ includes the success weight of the preceding
blocks. Its trace need not be one. For each input the nine answers
predict the remaining eleven.

An interval check reconstructs the effects independently using the
[port matrices](current.py). From right to left the hand undergoes
a ready filter $M$, two holds $U_pM$ and $U_1M$, then the strict
action $U_{1,b}(I-2D)M$, where $D$ selects the upper doublet.
Here all $M$ have price 3.5. Home 1 measures work before phase.
Work 1 acts with equal weights on the two levels mixed in its phase
basis. Thus its joint probability weights in phase order are
$(2,11,11,2,2)/15$. Write $q,p_*,h$ for upper readiness at 3.5, 3
and 4. The other hands contribute $q^4p_*(1-q)$ to every row.
For a numerical inverse $B$ the interval calculation bounds
$\|I-BH\|_\infty<1$ and
$\|H^{-1}\|_\infty\le\|B\|_\infty/(1-\|I-BH\|_\infty)<200000$.

## 2a · Held answers from the two gaps

For $j=1,3$ define

$$
 V_j(k)=\frac{\rho_{j0}(k)}{\sqrt{\rho_{jj}(k)\rho_{00}(k)}} ,
 \qquad
 F_j(k)=\frac{V_j(k)}{V_j(0)}
          \exp[-ik\theta\,{\bf1}_{\rm moving}{\bf1}_{j=3}].
$$

Check the moduli **before** dividing by the baseline. All are one
in the exact model since the conditional hand remains a single ray.
The [moving dial](MOVING_DIAL.md) supplies the lower step and the
[separate refund calibration](RETURN_CALIBRATION.md) supplies the
upper step and the link angle. They use different preparations.
The sign convention agrees with the returned vacancy's adjoint link.
For $\gamma=(3+\sqrt5)/2$ the exact model gives

$$
 \omega_1=1/16,\quad \omega_3=\gamma/16,\quad
 \theta=5/18,\qquad F_j(k)=\exp(-i\omega_j\,4k).
$$

This follows from the ready amplitude at score $g$, proportional to
$\exp[(1/2-i)g/16]$ at every price. On a moving block the upper part
also acquires $+\theta$ relative to the lower part. The measured upper
angle after four trips is −1.506923 radians before subtraction and
−2.618034 afterwards. The lower angle is −1.000000 in both readings.
Omitting the link would miss the joint clock comparison.

To withhold **every** detector answer at two and four blocks, first
infer the populations $P_j$ at zero and one. Predict
$P_j(k)=P_j(0)[P_j(1)/P_j(0)]^k$ from restoration of the spectator
and the repeated diagonal action. Apply the calibrated phases above
to the baseline coherences, restore the link and predict all twenty
adjusted answers. All 80 predictions agree within $10^{-13}$ in the
calculation. The following probabilities condition on matching through
work 1 for port 0 and choice 0, after predicting the joint rates.

| Blocks | Trip | Phase 0 at 1 | With an extra low period | Match through work 1 per opening |
|---:|---|---:|---:|---:|
| 2 | Stationary | .136548 | .214510 | $4.34\,10^{-29}$ |
| 2 | Moving | .141937 | .227220 | $1.77\,10^{-22}$ |
| 4 | Stationary | .277898 | .237324 | $3.13\,10^{-48}$ |
| 4 | Moving | .230285 | .289416 | $5.25\,10^{-35}$ |

## 2b · Which elapsed times remain possible?

Consider a proposed **common** random real time $T$ on the matched
prefix, with the calibrated gaps, link and reference axes fixed.
Suppose its two compensated complex means are $F_j(k)$. With $t=4k$
the two expectations of $1-\cos(\omega_j(T-t))$ vanish. Each integrand
is nonnegative and bounded. The frequency ratio $\gamma$ is irrational.
The [two-frequency proposition](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1685)
and [common_random_time](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63)
therefore give **$T=4k$ almost surely**. Irrationality follows from
the declared exact scores. A pair of rounded frequency estimates
cannot certify it.

Even random nonnegative attenuation of the three components is
allowed under a diagonal clock explanation. For a hidden history
write $a_j$ for the resulting complex amplitudes, including its
success weight. The detector reconstructs the averages of
$a_j\bar a_i$. Equality $|V_j|=1$ saturates Cauchy–Schwarz, so
$a_j$ is a fixed complex multiple of $a_0$ almost surely for both
$j$. On histories of nonzero weight all three phases therefore
agree with the measured ratios. Histories invisible in all three
components have no weight in this inference. This reasoning assumes
the three-level support, a common time and no extra phase that
depends on the hidden history. Arbitrarily varying the reference
phase between preparations could absorb a clock shift.

### Finite errors and late returns

Suppose every adjusted input probability, including those of the
calibrating preparations, has absolute error at most $\epsilon=10^{-13}$.
Each calibration entry changes by at most $2\epsilon$. The input
coordinates have magnitude at most one. Therefore inversion changes
each by at most

$$
 \delta=\frac{19\epsilon\cdot200000}{1-18\epsilon\cdot200000}.
$$

The exact-model lower bound on both $2|\rho_{j0}|$ is .008 through
four blocks. The smallest starting value is $1/\sqrt5$, the lower
coherence shrinks by $\exp(-22/32)$ per block, and the smallest peer
factor is $q^2h^2$ per block. This gives an angular error below .0002
per argument from $\sqrt2\delta<.008\sin(.0002)$. Comparing two
arguments doubles that allowance. Add $k$ times any error in the
link angle. These are conditional tolerances on probabilities
with the proposal weights removed. They are far beyond the archive.

Take exact frequencies and suppose the total wrapped phase errors
from a proposed deterministic time are each at most .001 radian.
Restrict $|T-t|\le6400$. The low fringe puts $(T-t)/16$ within .001
of $2\pi l$, $|l|\le64$. For $1\le|l|\le64$ the high offset
$2\pi\gamma l$ is more than .05 radians from any whole turn.
Since $(1+\gamma).001<.05$, only $l=0$ remains. Thus
$|T-t|\le.016$ ticks.

For a common distribution with true complex means, use the sum of
the two cosine deficits instead of the angle alone. On
$.2\le|T-t|\le6400$ one wrapped error is at least .0125 by the same
calculation. A summed mean deficit at most .000002 bounds the
probability of that interval by $.000002/(1-\cos(.0125))<.026$.
This assumes common weighting or independent correction for the
attenuations. No such noise bound follows merely from signal angles.

Without a time bound, even an extra 46,368 low periods misses the
upper phase by only .000060601 radians. Irrational rotation permits
arbitrarily late near matches. Exact uniqueness and finite resolution
have different scopes.

**OW-02, OW-03 and OW-30.** This clock identifies elapsed material
ticks on a selected excursion and gives the same count when the
vacancy stays at home. It uses supplied starting coherence and a destructive readout.
The [rest-frequency theorem](../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
requires a positive mass and a frame and evaluates a declared plane
wave. Neither gap supplies that mass. Independent recoil and rest
energy after separating [trail work](COPY_WORK.md), proper time and
the spatial phase of the same free excitation remain open.
