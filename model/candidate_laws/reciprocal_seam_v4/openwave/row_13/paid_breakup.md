# How much must the apparatus deliver to separate two colour triples?

**Forcing a vacancy between two colour singlets of three positives each raises the peak mean price above every free reading on both mobile guides.** The apparatus pays for the intervention and each subsequent change of contacts. There is a cheaper way to separate a colourless fragment. The distinction matters for the claim of binding.

[Simulated readings](paid_breakup.json) · [Calculation](paid_breakup.py) · [Checks](test_paid_breakup.py) · [Free tags](singlet_cuts.md) · [Switch receiver](switch_receiver.md)

## 2a · What the holders compare

Use the [two low lines of each mobile guide](../row_14/mobile_charge.md) with the same three charge and sign questions. The ten holders from 1557806147 to 1557806862 keep 1557806145 parked on the left, fixed exterior, parked faces, all electric writes and their four continuing counts per sweep including waits. The [wiring](paid_breakup.json) comes from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are calculated follow-ups. The inventory, preparations and instruments are supplied.

At a chosen visit boundary allow a controlled pulse. On fresh trials ask at release whether the vacancy has three positives on each side with both triples in their alternating colour combinations. Require probability at least 1−10⁻⁸ **over all attempts**. On other copies leave no record at release. Let all contacts continue. Stop independently at the release boundary or after one, two or three visits. At each stop measure the cumulative mean loss of the pulse and switch supplies, including the change to the matching due there. Use the largest of the four means. No choice of stopping time depends on an outcome.

Let h be the incoming active mean. Add h to this peak debit for the following table. Units are radians per continuing record, dropping the unchanged parked contribution on both sides.

| Comparison | N | P |
|---|---:|---:|
| Free guide, every offset and age, upper bound | .986 | 1.263 |
| Required peak after division, any starting offset | >1.397 | >1.397 |
| Least peak after division just before D, lower bound | >1.437 | >1.482 |
| Achievable peak from a known pure low input just before D | <1.441 | <1.486 |

For example, before D every low input has h below .507 N or .503 P. At least one stop therefore requires **over .930 N or .979 P of net mean supply** from that start. For a particular preparation subtract its own h from both ends of the peak interval. This is a bound on a maximum of expected debits. It does not price the largest fluctuation of a single trial, the cost between stops or the capacity needed for a coherent reference.

## 1 · Why a peak is unavoidable

Use the [active price](../../SPEC.md#switching-contacts) H of the current matching, including waits. Each visit preserves its own H. The controlled pulse must conserve guide plus apparatus price between its endpoints, including any ancillas. After release use a fresh switch supply as below. Thus at each stop the combined mean loss equals the current guide mean minus h. One does not add successive guide prices as payments.

First calculate unmetered motion. Let V contain all 360 separated columns from the [four-visit comparison](finite_threshold.md). The vacancy order, weak positions and coherent mixtures are unrestricted within this detector. For free prefix Uⱼ to stop j form

    Mⱼ = V† Uⱼ† Hⱼ Uⱼ V.

A convex combination gives a lower bound on the largest mean. Give A, B and C weight 1/3 each, leaving the D turn in place with weight zero. All eight combinations of guide and starting point exceed 1.398 I. For the D start sharpen this with weights on D,A,B,C of (0,223,383,394)/1000 on N and (0,214,385,401)/1000 on P. The resulting floors d are 1.438 and 1.483. These weights were selected by numerical exploration. They enter the inequality alone, with no changes to the experiment.

The calculation factors each combination after subtracting 1.3982 I or (d+.00015) I. The maximum absolute residual row sum is below 10⁻¹⁰. Assume total assembly and numerical error below .0001 in operator norm, as in the earlier comparison. For actual split probability p use positivity and H≤8I on these inventories. The norm of the square root of the weighted price on the two components gives the lower bound

    (√(dp) − √(8(1−p)))²

when the bracket is positive. This holds with an arbitrary reference by purification. The fresh switch supply changes each mean by at most the bias below. The free ceilings use [four probes](split_mark.json) on each low pair at every offset, with the [two-line reconstruction](split_mark.md#scope-and-errors). Further whole sweeps change only the phases under the stationary calibration. No first tag measurement selects a successful subgroup.

## 2a · Pay the pulse and the switches

For each guide at D take y from the lowest computed column of the weighted matrix lifted by V. Its measured prices certify the upper bound without needing exact optimality. Given a known pure low input x, fix the phase of y so the overlap is real. Use two identical [supplied binary pulses](split_action.md) on the projector onto the normalized difference x−y. Together they reflect x to y. This is a collective operation on the guide and its writes. It uses no already divided donor. The control is tailored to x. The lower bound allows every input on the pair, including mixtures.

Use the [finite store construction](switch_receiver.md) with **one ladder per distinct total matching price** for that matching. These are collective, independently supplied ladders. Each has the sine packet on L=262143 rungs, with two guards on each side, c=cos(π/(L+1)) and compensated phases. T raises the ladder corresponding to the actual price projector. For the pulse pair W implement T†WT as one conserving operation. Each component takes the incoming price into the store and withdraws the outgoing price. Extend the isometry on padded inputs unitarily within total price sectors. Read the final prices against the prepared means. Reading the initial rungs individually would destroy the calibration.

The conditional raise or lowering changes an untouched packet in vector norm by √(2(1−c)). Thus the pulse output differs from y with untouched stores by at most twice this, plus .00001 allowed preparation and pulse error, below .000035. The miss probability is below 10⁻⁸. For the fresh switch bank the [telescoping identity](switch_receiver.md) gives T_end† Uⱼ T_start. Distinct initial prices shift different ladders, giving overlap c². Tracing the initial raise thus mixes the identity with dephasing of weight 1−c². The final lowering preserves the final price. The bias on any mean is at most 8(1−c²), including when the pulse apparatus remains correlated with the guide.

The receipt records the following ideal predictions before the finite allowances.

| D launch | D | A | B | C | Same gap question after four visits |
|---|---:|---:|---:|---:|---:|
| N | 1.363965 | 1.437397 | 1.438666 | 1.439894 | .26067 |
| P | 1.396112 | 1.484809 | 1.483064 | 1.482742 | .25943 |

Allow .00012 per measured price, covering .00002 per electric mean or odd frequency, scale and rounding. The free two-line bound costs four times that allowance. For the prepared y add eight times the pulse vector error and the switch bias. The split reliability is a theoretical consequence of the supplied coherent apparatus. A direct verification would require resolving rare failures.

## Controls and scope

* **Receiver check.** On separate runs terminate at one toggle with the [three-replica instrument](switch_receiver.md). At A→B on P its raw positive-phase loss is +.170885. The two-phase calibration gives −.001745, agreeing with the independent material difference. The receipt stores both raw loss hit rates per link in billionths. Decode 8(p−1/2) and combine as (3L₊−L₋)/2. At .000001 error per hit the five toggles together cost at most .00008. Visits list the electric mean then odd rates, also in billionths. The large stores are treated by the finite bound. The checks directly simulate a smaller bank on a detuned contact.
* **A cheaper split.** On P before B allow all six positives to stay on one side of the vacancy with a nonempty colourless fragment across it. The 1,080 columns of that sector admit a preparation with prices .900906, .899568, .899237, .900437 in B,C,D,A order. Use the same two pulses and supplies. Even with allowances its peak is below .902. Every low P input starts above 1.025 there. Hence a division by this broader test can return work at every stop.
* **Release.** The last column uses fresh trials with no intermediate mark. The same split becomes much less likely. This finite comparison permits recapture. It establishes neither permanent escape nor binding against every channel. The price of preparing and resetting the apparatus, identification of the tags with quarks and a rest-energy standard remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.paid_breakup"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_paid_breakup"
~~~
