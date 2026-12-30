# Can two observers follow one sign through the handoff?

**Yes, on a specified instrument.** After a single released deposit reaches P and then Y, receivers 33360898 and 33363999 each recover the same change, −1 modulo six, from their own incoming payments. They even agree on a finer reading, +11 modulo 30. Removing the extra unit at Y clears the common reading. Both receivers can still tell from their individual words that the transfer took place.

This is a calibrated counter on level-indexed repair v0.1. The final law remains open. Ordinary local grants reproduce the detection. We have no measurement coupling this sign to an electric field.

[Cross-check with two receipt clocks](CLOCKS.md) · The common count reaches 360 positions when either receiver also compares with the line clock. Three P deposits and eight Y deposits have the same advances on both clocks alone.

[Initial question](PLAN.md) · [Predictions before flight](PREDICTIONS.md) · [Physical contacts](rig.py) · [Native acquisition](acquire.py) · [Records](books.json.gz) · [Cycle calculation](cycle.py) · [Independent replay](read.py)

## 2a · What the first detector cannot do

In the [eight-worker laboratory](../README.md), let $p$ and $y$ advance the ready doors after one redeemed deposit at P or Y. Hold the exterior receivers closed to outgoing service. The recorded payments give $p=y^3$ on **all 2,466 enrolled settings**. In fact three Y deposits take Y through one full turn. Two payments leave through the two exterior outlets and the third goes to P. Clearing P then has precisely the effect of one P deposit. One can delay service at P during the turn. Legal issues from different funded workers commute, each worker uses its own fixed sequence, and clearing terminates since every worker has a path to an outlet. Equivalently, no legal sequence can first exceed a completed clearing count at any worker, since it would have received no more funds than in that clearing.

Suppose **any** joint reading of the eight doors gains the same fixed $a$ on either deposit. Then $3a=a$, so $a=-a$. With the exterior grounded, no such reading distinguishes opposite signs. This includes nonlinear readings and tests repeated on a fixed number of identical copies. It leaves questions that use other records open.

Now include the actual exterior gains. Write $w$ for the gain at the paid outlet, with all unpriced outlets counted at zero.

| Input | +3 | −3 | −4 | 0 | Mean |
| --- | ---: | ---: | ---: | ---: | ---: |
| P | 216 | 54 | 738 | 1,458 | −1 |
| Y | 72 | 18 | 1,890 | 486 | −3 |

Section 6 of the [gauge paper](../../../../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex) identifies a full electric turn on its five-level code with a colour centre operation. A colour singlet must return unchanged. A whole charge alone does not establish a singlet.

Try assigning $w/3$ electric units, so Y's **mean** becomes −1. The trial turn at Y is then nontrivial in 1,890 individual shots. Even allowing any joint door correction $F$, a full turn trivial in every shot at both locations would require
$w+F(\mathrm{end})-F(\mathrm{start})=0$ modulo three.
The three Y shots and the corresponding P shot have the same endpoints but their paid gains differ by **−8** each time. This contradiction survives any choice of reference for $F$. It also holds with arbitrary circle phases by dividing the two products of phases. It excludes this conversion for these records. The turns are a consistency calculation. No phase was measured.

## 2a · Build the instrument from two adjacent faces

Use [the two hexagons](PREDICTIONS.md) beyond the incoming seventh payment. The new workers include P and Y. Both receivers are outside. Fix a symmetric price on each pair of workers, ground the exterior, and count a far deposit as −1. A local register adds its deposit price $h_u$ per unit and a door offset. When $u$ pays $v$, advance that offset by $h_u-h_v$. The sum of the registers is unchanged. For the offset to return after a turn we need $3h_u=\sum_{v\sim u}h_v$.

Starting from a common near price $a$, these equations give the five successive prices
$(a,2a,5a,8a,19a)$ and $30a=0$. Since $19^2=1$ modulo 30, the far standard fixes $a=11$ modulo 30. Thus a near deposit gives −1 modulo six. At the handoff P's offset changes by **zero**. After Y pays 33360903, the far side of that payment carries 22 and Y retains $11-22$ modulo 30. The common local price covers the P to Y handoff. The next comparison needs the retained offset.

**Size of the instrument.** Among grounded additive door accounts on this contact graph with the same nonzero ternary price at P and Y, ten nonzero workers are necessary. Normalize both prices to $2$ modulo three. Starting with that edge, complete every nonzero worker's three neighbours with all prices summing to zero modulo three. Branch only at unassigned neighbours, prune above ten nonzero workers, and stop extending at zeros. This enumerates the connected nonzero component of any solution. The [finite check](cycle.py) finds eleven assignments at ten and none smaller. Zero workers outside the component may be grounded. The bound concerns this class of readings.

**What else could the same words mean?** Modulo six, reverse the prices on one part of this bipartite graph. The three-door equations still hold because $3h=-3h$. Keep the far standard at 33363981. P still has −1 and Y now has +1. The other far standard and the stipulated symmetry distinguish the calibrations. The equality at the near pair is a property of the specified comparison.

## 2b · Independent prediction and test

On separate copies after guide payments seven through ten, give every worker one grant and let the workers finish. This fills the reserves even in the vacancy control. The common preparation adds the same total on each copy. Next buy 384 individual clearings at 33363981. After each, separately fund one complete turn at each interval payer. Each reader receives one interval mark, preceded by zero or one signal. Its own marks delimit the readings. Neither the source location nor the other reader's answers enter its decoder.

| Reader | Signal from | Mark from | After payment seven | After eight, nine or ten |
| --- | ---: | ---: | ---: | ---: |
| 33360898 | 33360903 | 32674309 | 10 hits | 11 hits |
| 33363999 | 33363992 | 33363996 | 71 hits | 70 hits |

The two hit **sequences** give the same common change despite opposite count differences. For every one of $3^{10}=59,049$ possible initial door settings the [calculation](cycle.py) follows each probe to its exterior receipt. Each reader has 11,880 distinct words in one-to-one correspondence with the 11,880 resulting settings. Thus either word alone specifies the final door contribution. Subtract the baseline at seven payments. All assay grants cancel in the difference.

**Why 30 is the largest common cycle.** On those 11,880 settings, P and Y act as commuting permutations. Each has three cycles of length 3,960. The relative operation $py^{-1}$ has 30 cycles of length 396. Every reading with equal constant increments for P and Y must be constant on each relative cycle. The 30 prices distinguish all 30 cycles, and adding 11 visits every price. This proves the upper bound even without assuming an additive formula over workers. The predicted first positive batch size where P and Y give the same complete word is 396. After the same clearing and probe grants, each additional deposit acts on the final setting by the corresponding permutation, by order independence.

**Checks on paid books.** Both optical senses use the original catch from 1940. The path, source and priming payments agree with the first laboratory's collar 4. We took 30 readings on each of six mounts, including both senses on collars 5, 6 and 7. On collar 5 the passive outlet 33363982 lacks two other possible suppliers. Its receipts use slot 3 instead of 5. All remaining words agree across widths. The same 30 local sites have matching contacts on levels 12 through 202. This last result transports the contact calculation under matched preparation. We executed the new flights on the Level 202 patch.

* Direct near purchases of 1, 2, 3, 6, 30, 395 or 397 units give different full words at P and Y. At 396 both receivers report identical words for the two purchases. At 30 the common reading has already returned to baseline.
* A local replacement restores the entire response at either stop. Removing the unit at P restores the baseline word. Removing it at Y restores both baseline **counts** and the common reading. At 33360898, hits move from intervals 123, 194 and 264 to 145, 216 and 275. At 33363999 the first difference is at interval 125.
* A unit supplied directly at P before the crossing reproduces both flight words after the crossing. A unit supplied at Y then, without the P payment, gives the same common price and different words. The retained transfer record distinguishes these preparations.

These are exact comparisons with fixed preparation, permissions and error-free local words. The instrument supplies grants, framing and the choice of standards. No clock rate, particle species or mass follows from the count. Run `python -IBS read.py` to check the closed calculations and all recorded issues, or `python -IB acquire.py` with the native prerequisites to repeat the acquisitions.
