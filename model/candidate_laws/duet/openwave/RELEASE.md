# Can observer 2 read the source phase on its first contact?

**Yes, on a free vacancy and double release.** Change only a relative
phase at 0. A specified first-contact outcome at 2 changes in probability
by more than 0.0006. The bound includes missed routes and waits.
Observer 2 needs no earlier report from 0 or 1. This is a finite prediction
from the [original Duet rule](../SPEC.md). It uses a different opening
from the [settled pulse](row_04/README.md).

## 2a · The receiver's own test

Begin with a vacancy at 0, a double at 2 and single loads elsewhere.
The electric readings start at zero. At 0 and 1 give each store one
half above the minimum. All other stores start at the minimum. Prepare
the upper doublet $(e_3\pm e_4)/\sqrt2$ at 0 and independently choose
either sign at 2. Use $e_3$ at other homes. Allow the ordinary free lottery.

At 2's **first local question** score one just when all three readings agree.

* The question is a load comparison with 1, with setting 0.
* It succeeds as a strict repair of a vacancy and double.
* The receiving phase detector at 2 returns outcome 4.

Score zero in every other case, including a wait at either end. Observer 2
therefore knows the answer by its first ready tick, even if its first
question ended in a wait. No individual bit identifies its source with
certainty. No common origin of elapsed time or distance is assumed.

### The two turns

Consider paths where the vacancy moves from 0 to 1 and then meets 2
without any other successful turn of its hand. Both active links initially
read zero. On the odd exchange the detector at 0 reads the other hand.
On the strict repair both hands are upper doublets. The joint sign is
global and the work filters act as scalars. The transported ray measured
at 2 is therefore

$$
U_0(-\pi/6)U_1(\pi/6)(e_3\pm e_4)/\sqrt2 .
$$

The squared component at index 4 gives probabilities 0.174726 for plus
and 0.825274 for minus. Reversing the sign prepared at receiver 2 leaves
both unchanged. The [calculation](release.py) checks the native detector
against this product. The selected work branches in the code evaluate
conditional probabilities. All unused outcomes sum to one because their
effects on the transported upper doublet are scalar or act on the other hand.

For a bound independent of numerical tolerance, the two rotation axes
from the [port projectors](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py) are $(a,-b,0)$ then
$(0,a,-b)$, with $a^2=(1+1/\sqrt5)/2$, $b^2=(1-1/\sqrt5)/2$ and
$a,b>0$. Put $c=\sqrt3/2$, $s=1/2$. The first rotation sends the positive
$x$ axis to $v=(c+(1-c)a^2,-(1-c)ab,sb)$. The difference of the two
outcome probabilities, $P_-(4)-P_+(4)$, is the final $z$ component

$$
c v_z+s a v_x-(1-c)b(a v_y-b v_z)>0.60 .
$$

The last term is positive. Use $a>0.85$, $b>0.52$ and $0.86<c<0.87$.

### Including every other history

Use the [two rates](row_04/README.md#why-an-arbitrarily-late-test-works)
$p$ at the minimum and $q$ with an extra half. These are also upper
bounds for arbitrary hands at those prices. Define

* $T=0.75(3/30)+0.25(3/12)=11/80$, the chance any proposal touches 2.
* $x=0.65/60$, the chance of one particular oriented load offer.
* $m=xq^2$ and $\ell=x p^2$.

Before cancellation the two load deviations cost two units. The remaining
one unit permits at most one edge with electric magnitude one. The
divergence identity then forces a vacancy arriving at 1 before any touch
of 2 to have moved from 0 across 0–1. To first make that move both
participants must have one extra half. Until 2 is touched, sum the chance
of a first such move over opportunities. It is at most
$\sum_{k\ge0}(1-T)^k m=m/T$. After that move, a strict comparison with
setting 0 on the first touch of 2 has probability at most $\ell/T$.
Thus the probability before filtering on outcome 4 is at most
$U=m\ell/T^2$ for either preparation.

For a lower bound keep paths with no earlier reserve payment, touch of 2
or successful 0–1 hold before the forward move. Those competing hazards
sum to at most $0.01+T+m$, since at most six directed reserve offers can
move funds. The forward hazard remains $m$. Other neighbours lack the
funds to turn the vacancy. Quiet turns at 1 preserve its doublet. After
the move all reserves are at the floor. Until 2 is touched, only the old
edge can turn the vacancy by a hold or reversal, with combined hazard
at most $2\ell$. Summing these two geometric bounds gives a contribution
of at least

$$
G=\frac{m}{T+2m+0.01}\frac{\ell}{T+2\ell}.
$$

For these paths the probability before the final detector is independent
of the sign. For each sign there is at most $U-G$ remaining probability
that can oppose the difference. Even in the worst case,

$$
P_-(\text{one})-P_+(\text{one})>1.6G-U>0.0006 .
$$

Indeed $G/U\ge T^2/[(T+2x+0.01)(T+2x)]=27225/38773$ and
$U>(0.9x/T)^2$. The [receipt](release.json) records this rational
bound. These are ensemble predictions. No sign was inferred from a
single draw and no proposal count was used as elapsed time.

## 2b · A separate joint check

After sharing records, require 0 and 1 to have the same first question,
a successful 0–1 swap. Require 1's second question to be 2's first,
a successful 1–2 strict comparison of either setting. The first two
hazards for any touch of the relevant homes are $67/240$ for 0,1,2
and $5/24$ for 1,2. The joint event has probability
$[m/(67/240)][2\ell/(5/24)]=0.0034460141$. Including outcome 4 gives
0.0013078107 for plus and 0.0021382033 for minus. This separate test
uses the matched event keys. The receiver-only bound needs none of
these extra records.

## 1 · What persists until the phase reading?

The [finite check](release.py) enumerates every load, face and reserve
choice up to the first strict repair. Waits add self-loops. The enumeration
tracks reachability only. The hands can change the probabilities.

| Spare halves | Reachable configurations before cancellation | Can reach cancellation | Longest shortest path in actions |
| --- | ---: | ---: | ---: |
| 1 at home 0 | 20 | 0 | — |
| 1 each at 0 and 1 | 216 | 216 | 11 |

With two halves there are 210 placements and six possible paid excursions.
Two configurations permit immediate cancellation. Whatever the history,
each required oriented load or reserve action has probability at least
$e^{-1/2}/600$ because no reserve exceeds four work units before
cancellation. Thus every block of 11 proposals has a uniform positive
chance of reaching strict repair. Cancellation occurs almost surely.
With only one half, an odd move cannot pay both ends. The same detector
returns zero for both signs. This is a control for access to the signal.

Until cancellation each vacancy exchange moves its upper hand. The work
and phase detectors act on the opposite hand. Readiness is scalar in this
sector, and link phases act equally on both components. Conditioned on
the recorded turns, the two signs therefore stay orthogonal until the
strict reading. A single terminal analyser can miss this distinction.
The first-question bound establishes an observable instance of it.

**Can an earlier observer read the same sign?** No native answer before
cancellation distinguishes the two preparations. Couple them by using
the same proposals and answers. Initially only the vacancy hand differs.
Its ready and wait probabilities agree. On an odd transfer the differing
ray goes to the new vacancy, while the same incoming single is read in
both preparations. Every other comparison either preserves the vacancy
or acts elsewhere. The enumeration checks the detector location on every
reachable load branch. Induction therefore gives identical probabilities
for every pre-cancellation record, including the timing and setting of
the strict comparison. That comparison is the first opportunity to read
the sign. A frequency estimate from repeated earlier clock answers cannot
use this phase on this preparation.

## What the result supports

* **OW-01.** The [rim theorem](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L370)
  assumes balanced initial charge and flux. Here the electric divergence
  measures the change from the opening loads. The [continuity argument](../../../../Lean/EventAlgebra/ObserverProtocol.lean#L160)
  for stock and link changes cannot identify an electric charge from that
  alone. A calibrated separation and recombination test must distinguish
  fractional responses where representable. The load alphabet supplies
  its own integers.
* **OW-08.** Two load deviations disappear. Two work units remain as
  squared seam cost, one unit as surplus reserve. The field has only two
  unit edges and every face is stable. No outgoing radiation or conjugate
  electric species has been identified. A radiation receiver must
  distinguish outgoing energy from this static record and resolve the
  requested photon channels.
* **OW-02, 03 and 30.** The [carried hand comparison](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L619)
  motivates following the hand to its next detector. This release shows
  free transport of a relative phase within a degenerate doublet. A
  rigid beat, calibrated mass and matter-wave dispersion require
  [additional readings](README.md#three-open-readings). The pulse that
  survives on the settled sphere and the vacancy that cancels here are
  different preparations. Their properties cannot be combined into one
  particle claim.
