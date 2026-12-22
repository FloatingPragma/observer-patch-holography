# Can a receiver read the route after the direct pulse?

**Yes, under the stated interpretation of causal order.** Across
five usable starts the new meters favour the earlier route
contrast by **7.55 detector errors**. The control gives 0.59.
Only one start crosses five errors alone. Three other starts
have no readings in the primary window. The result tests a
particular propagation model. It leaves open how an observer
would infer depth, curvature or a gravitational response.

[Plan](PLAN.md) · [24 settlements](sample/manifest.json) · [Reader](read.py)
· [Full comparison](result.json) · [Independent checks](test_pulse.py)

## 1 · Repeat the preparation with new meters

Run the [two cancellation paths and even control](../relay/README.md)
from the same eight random L2 openings. For each arm use the
[full simulation](../law.py) and a second legal schedule through
settlement. Both receivers, homes 0 and 319, check the deliveries.
These are new detector trials on the same starts. A receiver sees
one arm at a time. Comparing preparations and pooling across
starts are external experimental operations.

The opening errors are independent Gaussians of variance six.
Their average and half-difference are independent, each of
variance three. After the release label, keep the half-difference
and draw a fresh average separately in each arm. Also redraw
the four loop errors at each corner. This happens **during the
repair**. The fresh opening pair enters the comparison, and
the new reports enter the journal and its commitments. Preserve
the other draws, including the closing errors that can change
the order. Compare all transactions to the pilot. No winning
sign, appointment, close or hand outcome changed. Neither
the new opening averages nor the loop errors select the
subsequent transfers or the windows.

## 2a · What did the instruments record?

One measured scalar is a two-home opening average or one
component of a loop report. Let $D$ be the vector of earlier
A minus B readings in the retained window. The pilot used
common detector errors, so those differences give a prediction
under the instrument model. With fresh readings $A',B',C'$
the score and its predicted mean are

$$
Z=\frac{D\cdot(A'-B')}{\sqrt6\,\|D\|},
\qquad \mathbb E Z=\frac{\|D\|}{\sqrt6}.
$$

Conditionally the standard deviation is one. Substitute the
even control $C'$ for $B'$ to test zero contrast. The two
scores share $A'$ and have correlation one half. Concatenate
the selected vectors before normalizing for the pooled test.

| L2 start | Scalars | Predicted | Recorded | Control |
|---|---:|---:|---:|---:|
| 114093, 118093, 120093 | 0 each | — | — | — |
| 115093 | 72 | 1.37 | 1.56 | −1.09 |
| 116093 | 26 | 1.75 | 2.54 | 1.71 |
| 117093 | 749 | 4.55 | 5.29 | −0.65 |
| 119093 | 131 | 2.90 | 2.56 | 0.95 |
| 121093 | 306 | 2.81 | 3.85 | 0.89 |
| **Primary** | **1,284** | **6.48** | **7.55** | **0.59** |

The squared residual $\|A'-B'-D\|^2/6$ gives a two-sided
chi-square probability of 0.843 with 1,284 degrees of freedom.
Opening averages alone give 3.97 errors and loop readings
alone 6.43. Restricting to instruments entirely outside
the release homes gives **2.73** errors. The primary evidence
by itself is insufficient for a five-error remote detection.

## 2b · Which observations would a direct pulse miss?

Mark every release home at its close on label $r$. The
primary comparison allows a mark to traverse at most one
neighbour commitment per write. On both arms require that
every supporting home of a meter on write $t$ has all the
marks by close $t-2$. This leaves a full local interval before
the meter. A loop requires **all** incident homes. A seam
requires both endpoints. A home counts its own writes with
reference modular increment $\pi/(6\log 3)$. No conversion
of global service order to elapsed time enters this test.

Include opening and pre-update loop measurements through
the first label with a changed appointment order. They read
the field before that label's transfers. Earlier transfers
after the release agree. Extending through the first different
transfer gives 10.88 errors over 6,541 readings, 5.85 away
from the source. This later test permits earlier changes of
order. Propagating marks along actual contact slots instead
gives 8.26 errors at the primary cutoff. These windows overlap.

In flat unbounded 3+1D spacetime the retarded Green function
of the linear massless wave equation has support on the light
cone. See [Poisson, Pound and Vega, `1](https://arxiv.org/pdf/1102.0529#page=8).
For a test of that description assume all of the following.

* The change of physical source lies entirely in the causal
  past of the marked closes. It ends there. All other physical
  sources, incoming fields, event timings and calibrations
  match, even where a change in the opening comparison could
  affect another physical variable.
* The marked dependencies are physical causal links, a local
  write takes positive timelike duration, and the whole
  detector support follows the listed commitments. Thus each
  retained observation is strictly timelike after every
  changed source event.
* The meters respond locally without memory. There are no
  reflections, scattering or other channels. Only the direct
  retarded response carries the difference.

That conjunction predicts zero contrast. The fresh observations
disfavour it. Equal subsequent transfers alone do not guarantee
equal physical sources. The existing Shuttle links can store
the difference. Other possibilities include continued emission,
different clocks and propagation with tails. The
[OPH retarded reconstruction](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1993)
has separate geometric and field hypotheses. This experiment
does not establish them. For unmodified starts see the
[conditional route comparison](../late/README.md).
