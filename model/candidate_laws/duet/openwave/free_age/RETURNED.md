# Does returning the unit erase the visit?

22 December 2026 · [Native Duet check](returned.py) · [Source preparation](../../experiments/duet_counterturn/PLACEMENTS.md)

**Yes if both local hands are restored. Restoring the writing, prices, sign and travelling sign's orientation alone leaves a measurable alternative.** On the next completed move home 4 can receive a tag that was impossible before. Home 1 later sees the same final distribution from the sign. The amount refunded stays exactly one unit.

## 2a · Which event tests the return?

Use the 4–7 contact preparation on L0. Start all hands along $e_4$, a double at 0, vacancy at 1, vacancy at 4 and double at 7. All prices are 3 with a spare half at 1. Condition on an approved strict comparison 4–7 at setting 0 with work labels 3,3 and phase labels 4,4. Pay along 7→16→6 and 1→0. Move 0→4 with work 3 and phase 4 at 0. These are selected preparation records. At 4 and 7 prices are now 3, the written gain at 4 is +1 and the double is at 4.

Use only native offers on 4–7. Here each letter denotes an addressed request.

* **F** moves the double 4→7, cancels the writing and returns a half to each participant.
* **B** moves it 7→4, spends both halves and restores the writing.
* **H** chooses the load setting which holds the double where it is.
* **I** asks 4 to give 7 a spare half at the floor. On approval it reports an empty reserve.

Compare **HFHBI** and **IFHBH**. Both use the same multiset of requests. After each approved step they have the same loads, prices and writing. The joint price per home before each step reads 3, 3, 3.5, 3.5, 3. Use **IIIII** as a control with no unwinding. Hide every work and phase answer during the five steps. Each question counts on each participant’s own clock, including waits. Repeat each request through joint approval. This is a controlled schedule. No free journey rate is inferred.

The next request is **F** in every arm, chosen independently of the meter answers. Score whether this first attempt pays. Repeat to completion and read the work and phase labels at 4. On the next question both homes report 3.5. With all retries included the finite instrument predicts

| History | Paid on first attempt | Mean questions to payment | Work label 3 at 4 | Phase 1 or 2 at 4 |
|---|---:|---:|---:|---:|
| IIIII or HFHBI | .95337615 | 1.048904 | .73333333 | 0 |
| IFHBH | .94996946 | 1.053307 | .71878694 | .00003174245 |

These are probabilities and means calculated from the law. Work label 3 is a noisy meter answer. The balance change is the same in every completed transfer.

**Match even the observed clock counts.** Restrict the five preparation steps to five first-attempt approvals. This event has probability .69507970 for HFHBI and .68823652 for IFHBH. At the sixth shared question first-attempt payment probabilities are .95337615 and .95085834. The checker independently sums the positive native work and phase branches weighted by their reply probabilities, then divides by the branch mass for five approvals. This conditioning accounts for selective acceptance. The main comparison above keeps all histories.

## 1 · A returned sign and a changed single

Write $U$ for the positive port turn on 4–7. Each H acts by $U$ on the double and $U^\dagger$ on the single. Each move does the reverse before exchanging hands. Readiness and link factors on the double are scalar in its upper block and the receiving meter reads only the displaced single. Thus the two holds and two moves restore the sign direction on every history. The sign is pure and independent of 7 at the next request.

In HFHBI each hold and the next move cancel on the single before it is read. An upper $e_4$ returns phase 4 with certainty, at both readings. The final empty request leaves that direction unchanged. All future native comparisons on the same instructions therefore have the same law as after IIIII. The old records themselves remain distinguishable.

In IFHBH the first move reads $Ue_4$ instead. Its weight outside $e_4$ is .04847246. Phase 0 and 3 are opposite combinations of $e_3$ and $e_0$, giving the new single some lower clock weight. Ignoring the labels does not reverse the measurement. After the complete loop the lower weight at 7 is .02424399 over retries. At score $g$ the joint approval chance on the next attempt is $h_g=\exp((\gamma+g-6)/16)$ with $\gamma=(3+\sqrt5)/2$. For the measured mixture of weights $w_g$ the resulting first chance is $\sum_g w_g h_g$ and the mean number of offers is $\sum_g w_g/h_g$. No different price or remaining debt is needed.

**An exclusive reading.** In HFHBI the single is upper at the test move. The upper block cannot yield phase 1 or 2. In IFHBH one supported six-approval history has receiving (work, phase) replies (3,0) on F, (1,1) on B, then (1,1) on the new F. Its conditional probability given the offers exceeds $4.33\times10^{-7}$. To see why this is possible, after phase 0 the lower component at 4 points along $e_0$. Between the next two opposite turns the successful readiness filter has triplet entries $d_0,d_1,d_1$ with $d_0\ne d_1$. The $1,0$ element of the combined lower operation $U D U^\dagger$ equals $(d_0-d_1)U_{10}\overline{U_{00}}\ne0$. After projection to $e_1$ at 7 the following pair has a nonzero $1,1$ element. The detector calculation sums all branches without requiring the earlier labels to be read.

**Summing retries.** For each fixed request, write $D_j$ for the three diagonal failed reply operators and $K_m$ for the successful operators including the detector answers. Before summing $\sum_m K_m \rho K_m^\dagger$, replace each entry $\rho_{ab}$ by
$\rho_{ab}/(1-\sum_j (D_j)_{aa}\overline{(D_j)_{bb}})$.
This sums all failed words. Each denominator is safe because every score has strictly positive success probability and prices stay bounded. The implementation checks the contraction and unit trace. The numerical values use double precision. The erased control follows from the exact inverse turns.

## 2b · Which observer retains the distinction?

After the test F completes, append HHB. This restores the double's direction and both balances for any test outcome. Return 4→0, then cancel on 0–1 at setting 0. Complete every request even after refusals. No further operation touches 7. Work filters at cancellation are scalar on both upper hands, and the joint strict sign is a common phase. Home 1's complete final phase distribution is $(.0003071677,0,0,.0003071677,.9993856645)$ in all arms. The two written edges leave all faces stable. The checker verifies single loads, consent and the neighbour delivery bound.

The extra reading follows the previously measured single. A second permanent store of work and a universal material clock are both unnecessary for this comparison.

~~~sh
python -m model.candidate_laws.duet.openwave.free_age.returned
~~~
