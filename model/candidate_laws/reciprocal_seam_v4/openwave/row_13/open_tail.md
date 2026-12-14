# A separated member can pass the same three tags

**The nine start with all three tags and no possible contiguous colour-singlet division. At count nine observers can find an upper separated from the other eight by a vacancy and recover the very same ordered charges and signs.** On N the joint probability exceeds 70 per million original attempts. On P it exceeds 760 per million. Tag repetition alone can miss a real spatial separation on this test.

[Release](open_tail.py) · [Recorded probabilities](open_tail.json) · [Independent four-site check](test_open_tail.py) · [Closed guide](free_division.md) · [Price comparison](finite_threshold.md)

## 2a · Open two places

Use the [mobile low pairs](../row_14/mobile_charge.md) on 1557806147 through 1557806862, including every mixture or superposition of the two lines for each inventory at the A origin. The simulated follow-up uses Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep the ten-holder input, the same charge chart and the same nine internal exchange appointments. Start the companion farther left at 1557806159, an upper on N or a lower on P, with its exchange held. This is a supplied preparation. Its cut e is 0 or −3 in thirds. Keep the faces parked and exterior zero.

Add vacancies at 1557806156 and 1557806145 as sites 0 and 1. The original ten are now 2 through 11. Enrol all eleven internal exchanges. Count continuing records including waits. In left-link indices the actual layers are A (8,4,0), B (9,3,7,1), C (6,10,2), D (5). Keep all electric writes. Relative to the shorter closed guide, the two extra initial cuts each carry e and contribute e²/108 per wait. All original cuts agree at launch.

Read an upper U by occupancy and zero charge. A vacancy has the same charge. A positive C carries +1 and a lower −3 in thirds. Use two protocols on fresh copies. Score zero for every miss.

* **Unmarked.** Leave the launch untouched. At count five ask for U at 0 and a vacancy at 1. No upper reaches 0 sooner. This is a separation test without any initial tag requirement.
* **Tagged.** At release require positives at 2 and 11 and the [three ordered tags](mobile_nine.md#what-the-observers-can-repeat). Divide occupied ranks into consecutive triples. Each must contain two positives with even exchange sign. Record the ordered triple charges, preserving alternatives inside each answer. At count nine ask for U at 0, a vacancy at 1, and separately whether all three tags and the same charges also hold. There is no further intervention between the two records.

Initially the tagged branch rejects **every** [contiguous singlet cut](singlet_cuts.md). A division with no positives on one side is impossible with both ends positive. A three-plus-three colour division would require the alternating determinant on each side, forcing the first positive pair odd. At the last stop the upper at 0 is itself a colour singlet. Its parked companion is immediately to its left, outside the nine. The remaining eight occupied places carry the full six-positive singlet. The first reported triple can span that vacancy.

| Joint probability per original attempt | N | P |
|---|---:|---:|
| Unmarked gap at five | > .00470 | > .01170 |
| Tagged launch passes | > .294 | > .161 |
| Tagged launch and gap at nine | > .00135 | > .00340 |
| Also same ordered charges and signs | > .000070 | > .000760 |

## 1 · The first arrival is predictable

For the unmarked test only an upper initially at 2 can reach 0 at five. It exchanges with a vacancy at counts two and five. Each transfer has probability 1/2 and changes no electric cut. The result is a quarter of the initial upper probability at 2. A second reading predicts this from the opening itself. Let pₒ be the odd rate on link 1 immediately before count two, measured on separate copies. The outer input there is a fresh vacancy, so 2pₒ is the occupation probability at 2. In the supplied low pair the vacancy and the m uppers occur symmetrically among the neutral slots, with m=1 on N and 2 on P. Thus the unmarked probability is m(1−2pₒ)/4. This inference depends on the neutral-order preparation.

On a successful tagged launch a positive occupies 2 at the first B. The earliest upper must pass 3→2 at three, 2→1 at six and 1→0 at nine. On separate copies count the initial successes with an upper at 3 immediately after B, giving frequency f. The disjoint turn on 12 in B commutes with this question. For the leading four sites use

    ω² = (π/4)² + [(2e+1)/216]²,      p = [(π/4) sin ω / ω]².

This is the transfer probability when a positive crosses either zero-charge label with entering cut e. The probability for U against vacancy is 1/2. After the first B there are two routes to the isolated upper.

* The positive stayed at 2. The upper crosses it, then two vacancies. The contribution is f(1−p)p/4.
* The positive moved to 1, then stayed there at five. The upper crosses a vacancy, that positive and another vacancy. The contribution is fp²(1−p)/4.

These alternatives leave a vacancy or a positive respectively at 2 just after six. Subsequent evolution on sites 2–11 preserves their orthogonality when all those outputs are summed. If the positive went on to 0 at five, the upper can exchange with it there at nine, leaving the positive at 1. This adds fp³/4 to arrivals and nothing to the isolated reading. Thus the arrival rate is fp/4 and the isolated fraction among arrivals is 1−p². Holding just the exchange at three on link 2, while keeping its electric wait, removes every tagged upper arrival at nine. The smaller check exponentiates the joint generators directly. The full calculation propagates the amplitudes coherently, including for the final joint tag test where the route probabilities cannot simply be added.

### Resolution

Each side has 55,440 layouts and five colour directions per layout. The receipt gives probabilities in trillionths for the two lines and equal sums with relative phases 1 and i. For rates a,b,x,y let z=(a+b)/2. To certify a floor l require a,b>l and (a−l)(b−l)>(x−z)²+(y−z)². This checks the complete two-dimensional input space. The test raises every listed floor by .000080 before checking it, allowing .000020 absolute error per simulated probe probability including preparation, evolution and rounding. The reconstructed effect has norm error below four times that allowance. These are design tolerances, without assumed archive repetitions.

## What the opening costs

At count two the new exchange contributes (π/2)pₒ to the active duration response. Conditional on tagged success this is π/4. An electrically silent passage of U across vacancy can therefore involve a nonzero exchange response. The launch measurement, relocation of the companion, opening of contacts and their subsequent switching have no independently conserved mechanical work calibration here. The closed ten-holder low-line threshold does not apply after the tag measurement and opening.

The experiment establishes a finite spatial separation, including an explicit false positive for using repeated tags alone as a stability test. The receiver is the end of a finite path. Return remains possible. Neither irreversible escape, absolute binding energy nor identification with physical baryons follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$m.open_tail"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_open_tail"
~~~
