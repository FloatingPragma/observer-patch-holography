# Coherent charge exchange survives on all 352 spectroscopic pairs

[Offline check](CHECKS.md) · [Research version](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/PAIR_WINDOW.md) · [Draft](PR.md)

[Play the experiment](https://ldc.floatingpragma.ai/v5/?mode=world&view=replays&study=paired-charge) ·
[Registration](DATA.md) · [First detector counts](data/pair_window.json) ·
[Independent review](REVIEW.md) · [Finite proof](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/PairWindow.lean)

**OW-04 · Demonstrated on this family. Expected ✅ at this scope. HOLD.**
Every pair retains its distinctive charge difference. More importantly,
the two possible orders continue to interfere. In **every two successive
visits** at least one reversal rate differs by more than 34 percentage
points from a control that records the order just once after visit one.
Each stop uses separate copies. The uninterrupted arm has no such record.

## Why these preparations

The [published test](https://github.com/openwave-labs/openwave/blob/54a6e47987a948829da9086a06579c59dbdfeb08/MODELS.md#L105)
asks for persistence during free evolution. [M5](https://github.com/openwave-labs/openwave/blob/54a6e47987a948829da9086a06579c59dbdfeb08/MODELS.md#L167)
has credit on one finite box and window. [M10's review](https://github.com/openwave-labs/openwave/blob/54a6e47987a948829da9086a06579c59dbdfeb08/openwave/xperiments/m10_oph/research/findings/m10_4_maintainer_review.md#5-the-two-decisions)
asks whether a choice that enabled persistence was made to get it.
Binding, three independently steerable directions and a self-starting
launch are separate questions.

The [Collider's earlier spectroscopy](https://github.com/muellerberndt/large-defect-collider/blob/065f49e7f5da51c2cf2b5bc5f5151d0d3a3e820c/science/reciprocal_seam_v5/WORLD.md#2a-and-2b--paired-spectra-in-the-field-archive)
needed one contact to measure its frequency. We took **every** pair
from that study. This is a retrospective test on archived starts and
previously published simulations. The earlier [colour experiment](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/REVIEW.md)
has a different preparation and assessment.

* **2b.** The seven receivers in the [World reconstruction](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/world/README.md)
  agree on the first detector in each of four charts. Its position is
  unique among 152,773,440 shared openings. To identify the partner,
  use terminal load reports. In 19 cases the opening records and
  signed charge would also admit a different neighbour.
* **2a.** A and B record different charges. Both end single. All other
  enrolled neighbours ended double. The internal electric link is zero.
  The [registered release](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/SPEC.md#release-and-detection)
  includes the complete eligible component. No additional contact is
  suppressed. Release preserves both singles and leaves the exterior fixed.
* For example 1510228861 asks whether its charge has changed from −3 to
  its neighbour's 0 in thirds. The same answer is available as a change
  of +3 on the outward link. Each shared contact adds one local visit.
  The opening counts locate these homes and never time a later visit.

The [independent screen](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/pair_screen.py) starts with 896,813 sustained
field centres. Of 1,302,367 directed candidates, 1,302,001 have another
eligible exit and one lacks a witness. The remaining 365 include 13
pairs twice. The result has no implication for the prevalence of
particles or the survival rate on the excluded components. Release
start, fixed exterior, repetitions and terminal instrument are supplied.
No timed intervention or measurement sustains the free motion.

## From the two orders to arbitrarily late comparisons

For charge difference $q$ in thirds, swapping the stocks changes the
oriented link by the signed charge change at A. Swapping back restores
the original link. Thus [v5 dynamics](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/dynamics.py) restricts
each compatible sharp colour to exactly two orders with their links.
Their total weight is one by unitarity. The second stock supplies
the other value in A's charge measurement. Identical charges would
make this detector blind. Replacing one single by a vacancy changes
the signal and the allowed charge and load comparisons. We infer no
binding of two independently identifiable constituents.

Use $g=\pi/4$, $d=q^2/216$. Subtracting the common $g+d$ from the
generator gives the real symmetric matrix with diagonal $-d,d$ and
off-diagonal $-g$. Its square is $r^2 I$ for $r^2=g^2+d^2$.
Exponentiating from the sharp order therefore gives

$$
 p_n=A(1-\cos(n\omega))/2,\qquad A=g^2/r^2,\quad \omega=2r .
$$

Here $p_n$ is A's reversal frequency, with $A$ in formulas denoting
the oscillation amplitude. Neither charge conservation nor a label
that survives an exchange predicts this frequency. All compatible
colours give the same law. The first two rates identify the entire
sequence on integer visits by $c=\cos\omega=p_2/(2p_1)-1$ and
$A=2p_1/(1-c)$. No alias of the angle affects this prediction.

**Matched control.** Copy only the first answer and ignore that copy.
The two orders then start the remaining $n$ visits with probabilities
$1-p_1,p_1$. Symmetry of the two transition probabilities gives
$b_{n+1}=p_1+(1-2p_1)p_n$. Dephasing just before the final contact
gives the same marginal by interchanging $1$ and $n$. These are
different operations. The copy leaves both charges and their total
probability intact.

**Every genuine split.** Put $D_n=p_{n+1}-b_{n+1}$. The cosine
recurrence gives

$$
D_{n+2}-2cD_{n+1}+D_n=-2p_1(1-A)(1-c).
$$

For $0<p_1<1$ and $A<1$, at least one absolute gap in each block of
three stops is at least $p_1(1-A)(1-c)/(1+|c|)>0$. At $A=1$ the gap
is $\sin(n\omega)\sin\omega/2$. Consecutive zeros would require
$\sin\omega=0$, excluded by the split. Deterministic stay and swap
both fail this control. The proof in `ReciprocalSeamV5.PairWindow`,
`forcing` and `any_split` therefore needs no tuned exchange coefficient
or electric cost. The split is checked separately.

**Registered margin.** The [interval checks](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/test_pair_window.py) give
$A\ge .99$, $|c|\le .008$, $|p_1-.5|\le .001$ for $q=1,3,4$.
For $x=\cos(n\omega),y=\cos((n+1)\omega)$, the identity
$x^2+y^2-2cxy=1-c^2$ forces at least one of $|x|,|y|$ above .7.
That stop gives $p<.15$ or $p>.8415$. Any diagonal mixture entering
the final visit gives a frequency in $[.499,.501]$. Thus the maximum
absolute difference in that two-visit window exceeds .34.
`recurrence`, `invariant`, `large`, `mixture` and `distinguish` in
[Lean](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/PairWindow.lean) check this implication. With absolute error
$\epsilon$ per frequency the visible gap exceeds $.34-2\epsilon$.
A single chosen visit can have a much smaller gap. This proves
persistent interference on this instrument, without attributing a
trajectory or a definite intermediate charge to a copy.

## Direct checks and falsifiers

[The counts](data/pair_window.json) come from the [pinned Collider bank](https://github.com/muellerberndt/large-defect-collider/blob/065f49e7f5da51c2cf2b5bc5f5151d0d3a3e820c/docs/LSS/data/reciprocal_seam_v5/world/mass-pairs.json).
At each first home use just rates 1 and 2 to predict 103 and 257.
All 704 comparisons pass. The largest error is .00002528 rounded up.
Substituting the once-copied arm at 257 fails all 352 forecasts, with
a minimum change in the observed frequency above .00349. Substituting
a different charge contrast in the native law misses visit two by
more than .00277. The registered matrix agrees with all 1,760 simulated
rates to within .000000101. The [independent action comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/action/pair_spectrum.md)
uses this same instrument.

Each setting represents $N=2^{48}$ simulated trials. Conditional on
independent Bernoulli sampling within each setting, use the simultaneous
99.9% allowance $\sqrt{\log(3520/.001)/(2N)}+10^{-10}$ for the 1,760 rates.
[The replay](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/pair_window.py) bounds $c$ by opposite extremes of the
two early rate intervals, then bounds $A$ and $\arccos c$ on that box.
Allow their absolute errors plus terminal error, multiplying the angle
error by $n/2$. The largest allowance is below .00006411. The proof
above works on exact probabilities independently of the draws. The
held readings test the spectroscopy inference and are reused here.
These are calculations on fresh continuations of Level 202 v5 job
`20261216-v5-r13952-02` shot zero, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
python -B -m "$p.pair_window"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_pair_window" "$p.test_pair_sites"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v5/openwave/row_04/PairWindow.lean)
~~~

Optionally append `--source PATH/TO/mass-pairs.json` to the first
Python command. The [longer paths](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/FIELD.md) and [three-direction
tests](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/FIELD_PLANES.md) answer further questions outside this claim.
