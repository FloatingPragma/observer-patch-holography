# Four reports on Latch

**1 · Repair and 2a · observer measurements.** On ordinary L0
[Latch deliveries](../fit.npz) the [four-home comparison](../../unison_weave/GATE.md)
occurs **41 times in 140 active writes across 32 openings**. This
retrospective read verifies the [original receipts](../fit.json.gz)
and uses no new runs. [All outcomes](read.json) · [Reader](read.py) ·
[Checks](test_stock.py).

In 202612743 the [8–18 crossing](../crossing/PLAN.md) is in the first
write. In the **second** write, C–A–B–D are 12–11–16–6, starting with
loads 1,1,0,1. At their first local contacts 12 records 40 (two
singles) and 6 records 28 (vacancy received). The earliest example
by seed is 202612741, write 1, at 4–7–16–11. The two outer words are
30 and 40. The vacancy stayed with A. The appointments order these
records. No elapsed travel time enters the comparison.

## Which outcomes are counted

Use each write's delivered visit list. A and B meet first with A the
lower address, then each meets an outer neighbour, C or D, on that
neighbour's first visit. Enrol before the splits when C and D are
single and exactly one centre differs from single. Stop at these
contacts. The endpoints report **far** for two singles, **held** when
the inner neighbour keeps the discrepancy, and **received** otherwise.

| C | D | Seat | Observations |
| --- | --- | --- | ---: |
| received | far | C | 10 |
| held | far | A | 12 |
| far | held | B | 6 |
| far | received | D | 13 |

The [priority rule](../../unison_reply/law.py) uses previous
readings. [Latch](../law.py) draws fresh independent symmetric offer
errors after fixing that order. Each pair shares a common shift, so
the sign of its difference is fair under the ideal noise law. The
first odd split chooses the side, the next odd split chooses its
seat. The two singles on the other side produce one reading regardless
of the unused sign. The tests recover all 41 seats independently from
offer comparisons. The ideal probabilities follow from the law.
The sample alone cannot establish exact fairness.

## The finite implication

For D's probabilities $p$ and counts $r$ of **distinct compatible C
symbols**, write $Z=\sum r_i$ and $K=\sum p_i\log r_i$. The
[finite record bound](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2222)
and [cap_firstLaw_exact](../../../../Lean/Thermodynamics/CapFirstLaw.lean)
give $H(D)+K=\log Z-D_{\rm KL}(p\Vert r/Z)$. Here $r=(2,1,1)$.
The fair law gives $p=r/4$, $H(D)=1.03972$ and
$K=H(C\mid D)=0.34657$ nats. The empirical values are respectively
0.97948, 0.37193 and 0.36971. The stock gap is 0.03488 nats.
C alone estimates $K$ by twice its received fraction times $\log 2$,
giving 0.33812 on these same observations.

Two independent deletions test the counting. Keep just receipt or
nonreceipt at D and all of C. Four joint reports survive, with
multiplicities 3 and 1 and fair $K=0.75\log3$. Instead keep only the
incoming comparison at C and all of D. Seats C and A merge. Three joint
reports survive and $K=0$. Their fair probabilities remain 1/2, 1/4,
1/4, so the latter budget falls short of $\log3$ by 0.05889 nats.

## What would test area

At the original fair reading any smooth probability transfer gives
$\dot H=-\dot p_{\rm far}\log2=-\dot K$ by
[uniform_word_transfer](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean).
Conditioning on different earlier histories preserves the fair
probabilities. These examples supply no nonzero physical variation.

For equal independently measured proper volumes, the same three
records would need a separately measured rim with
$\eta(A_{\rm far}-A_{\rm held})=\log2$ and
$\eta(A_{\rm received}-A_{\rm held})=0$ for one calibrated $\eta$,
if all pairwise transfers are admitted. This is the constant-volume
case of **fixed_volume_capacity_bound** in the same module. Counting
contacts gives zero for both contrasts. An independent volume and
area comparison, the physical variations and a stress calibration
remain open. The common opening with the crossing does not identify
a ball or a gravitational response.

~~~sh
python -B -m model.candidate_laws.unison_latch.stock.read
python -B -m pytest -q model/candidate_laws/unison_latch/stock
~~~
