# How often must the two separated triples be seen?

**A 95% success rate suffices on either guide.** Keep every attempt. The four-stop peak then exceeds the entire free two-line range even with coherent interference between success and failure. A much smaller fraction already distinguishes the preparation from free motion.

[Calculated records](split_reliability.json) · [Calculation](split_reliability.py) · [Checks](test_split_reliability.py) · [Paid separation and controls](paid_breakup.md)

## 2a · Two questions with different thresholds

Use the same [signed ten holders](../row_14/mobile_charge.md) from 1557806147 to 1557806862 with 1557806145 parked, all electric writes, parked faces and fixed exterior. The release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the wiring. Preparations and meters are simulated follow-ups. Compare at any matched continuing count including waits. On one ensemble ask for the vacancy with three positives and their alternating colour sign on each side. On fresh copies omit that reading. Measure the largest of the four mean active prices from release through three more visits, with every switch paid as in the [peak test](paid_breakup.md). Subtract the incoming mean to recover the net peak debit. No readout intervenes in those four histories.

| Probability of the separation answer | N | P |
|---|---:|---:|
| Every free stop on the two calibrated lines, upper bound | .0030 | .0038 |
| Achieved while still within the free peak ceiling, lower bound | .60 | .88 |
| Sufficient to exceed that ceiling, any starting offset | .802 | .942 |

Thus the least reliability that would force the price conclusion lies between the last two entries in each column. The upper entries concern true frequencies. For an uncertain split reading use its lower confidence limit to claim an excess. No detection of one event suffices.

For the free bound use the two low lines and their equal sums at relative phases 1 and i. The four frequencies a,b,u,v determine the largest value as m+√[(a−m)²+(u−m)²+(v−m)²], m=(a+b)/2. Add four times .00002 per frequency including preparation and numerical error. The first line checks against the [independent projection](paid_gap.md). Each later whole sweep rotates only the phases on this calibrated preparation. The result covers mixtures. The 360 split directions used for the price test need no restriction to the launch sector inside the full signed inventory.

## 1 · Keep the cross terms

For any starting point express the four active prices in the frame between the second and third turns. This is just a unitary change of basis. Use their weighted average H, with nonnegative weights summing to one. The peak dominates this average. Let W be the 360 orthonormal split columns transported into the same frame. Define

    Q = I−WW†,    M = W†HW,    R = QHW,    D = QHQ.

Write a normalized input as Wy+z with Qz=z and p=‖y‖². The exact cross term in the price is 2 Re ⟨z,Ry⟩. For any map Z into Q and any s>0, complete two squares to obtain

    ⟨H⟩ ≥ ⟨y,Ky⟩ − s(1−p),
    K = M − Z†DZ − (R+DZ)†(R+DZ)/s.

The excess equals ‖√D(z−Zy)‖² + ‖√s z+(R+DZ)y/√s‖². Thus any checked K≥dI implies a peak at least dp−s(1−p). This argument works for mixtures and entangled inputs. Discarding interference by recording success during flight would change the experiment.

Use Z=RA. The script chooses A by solving the small regularized linear system from minimizing the trace of the two penalty terms in K. Only the resulting squares enter the bound. Weights and s were chosen after inspecting the operators. At the four offsets A through D the certified lower bounds on K are

| Guide | s | A | B | C | D |
|---|---:|---:|---:|---:|---:|
| N | .20 | 1.291 | 1.280 | 1.353 | 1.288 |
| P | .55 | 1.377 | 1.390 | 1.429 | 1.381 |

At each offset the Cholesky check subtracts an additional .00015, with absolute residual row sum below 10⁻¹⁰. Assume total assembly and arithmetic error in K below .0001 in operator norm. At the stated sufficient probabilities subtract another 10⁻⁸ for the [fresh switch supply](paid_breakup.md#2a--pay-the-pulse-and-the-switches). The peak still exceeds .986 N or 1.263 P. This calculation uses the active price, in angular units per continuing record, dropping the common parked term.

## 2a · Compare the four readings at matching stops

**If the split frequency reaches 79% on either guide, at least one of the four mean active prices must exceed its matched free reading.** This answers a different question from exceeding the largest free price. It requires no assumption about work during the pulse.

Use one repeatable release in the full 12,600-dimensional signed inventory. Use one fixed free preparation on its low pair as the reference, with the same starting visit. Compare the four means at corresponding continuing counts on separate copies. Measure the electric and exchange contributions [directly](paid_breakup.md#2a--what-the-holders-compare). In both arms keep all subsequent visits unchanged. The premise is that none of the four means increases. No split answer is selected in either price ensemble.

Average the four [unmarked prices](split_mark.json) using the same weights as H, then maximize over the free input by the four-probe formula. These upper bounds F include .00048 error on the reconstructed free maximum.

| Guide | Start A | B | C | D | Split probability if all four readings pass |
|---|---:|---:|---:|---:|---:|
| N | .85260 | .86144 | .86737 | .86086 | < .718 |
| P | .92583 | .91077 | .94261 | .95924 | < .782 |

The weights are nonnegative. Thus dp−s(1−p) ≤ F for ideal comparisons. The last column bounds (F+s+.00024+.00000002)/(d+s) over the starting points. This allows .00012 per arm on the compared prices and another 10⁻⁸ per arm if using the specified fresh switch banks. Comparing a different reference at each stop would invalidate the common-input maximization.

## 2a · A single price can admit a split

Conversely, a certain split being excluded does not make the probability of a split answer zero. The very same free matrices have **least** probabilities above .00142 N and .00239 P after allowances, at every free age. Even a joint test of a low active price and a separated pair can succeed.

Stop just before D on link 3 between 1557804864 and 1557804352. Of the 360 split layouts keep only those for which exchanging these two places still leaves three positives on each side of the vacancy. This test keeps both orders coherently. The resulting 240 columns are invariant under D. On a pair of positives in the same determinant the swap has sign minus. Other swaps preserve the ordered positives or exchange identical weak labels. Electric prices are diagonal. Thus this stricter split projector commutes with the active price. The entire 360-column projector need not commute with it.

On this subset ask whether the active price is at most .35. Use a joint analyser supplied in the same angular units. The check constructs the restricted matrix both using the full generator and independently by pairing the layouts and adding the electric and swap terms. There are 48 N and 49 P orthogonal modes retained by the more conservative cut .334, all priced at most 1/3. Count only these towards a lower bound. Assume absolute price error below .01, so none can cross .35. Allow .00002 per joint frequency including preparation and sign resolution. Four probes at D give a joint rate above **.00017 N and .00065 P** for every input on the low pair, at any whole-sweep age. This is an unconditional rate. A generic joint analysis must leave the two orders coherent.

For a separate exact control, take the equal sum of layouts 1114051115 and 1110451115 on N. Replace the last 5 by 4 on P. Each 1 denotes a positive in its alternating triple, 4 an upper, 5 a lower and 0 the vacancy. D sees the even upper–vacancy exchange and identical electric prices in both orders. This certain split costs exactly 46/108 on N or 19/108 on P, below the corresponding free D minima of over .460 and .361. Only the P example is below .35. On the next four stops including D the peaks exceed 3.93 and 3.71 respectively. A low initial reading leaves the later switch costs unconstrained by that reading alone.

## 2a · Why a high success rate alone can mislead

To find inexpensive controls, allow a supplied coherent preparation within the same inventory. On N before D, favour the split projector minus a weighted sum of the four prices. Mix nine parts of that trial with one part of the first free line. On P before A, search for a small coherent correction to the split direction suggested by K, using the price operators projected onto Q. Search optimality is immaterial. The receipt keeps the trial probabilities **before** the N mixing, then the electric mean and active odd frequencies on each visit, in billionths.

Both trials can be reached from a known pure preparation by the two [paid pulses](paid_breakup.md), randomizing on N and retaining the blank attempts. Allow .0001 on the trial success and .00041 on the peak, covering the finite supplies, preparation and price readings under the earlier assumptions. Compare to a reachable free peak at B from the [unmarked records](split_mark.json) with .00048 uncertainty. These controls concern the maximum over free inputs. They need not cost less than the particular initial preparation.

Neither the price crossing nor a high split rate establishes independent fragments at late times. A colourless fragment has a different threshold, and the comparison does not identify the tags as quarks or calibrate a rest mass.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.split_reliability"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_split_reliability"
~~~
