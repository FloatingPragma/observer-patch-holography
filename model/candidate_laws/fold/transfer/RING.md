# Locating several changes from a return

[Fold](../README.md) · [Plan](RING_PLAN.md) · [Anonymous reader](inverse.py) · [First cohort](ring.json) · [Independent checks](ring_held.json)

**2a · Observer measurements.** Nine signed means from the end of one circuit recover the four local preparation directions within the reported intervals. This uses many independent repetitions of that circuit. On both spheres the reader locates both tilted preparations before opening the pair or local measurements.

**2b · Shared events.** Starting at home 2 the order is 2, 3, 8, 18, 9, 2. On the refinement it is 10, 13, 33, 74, 36, 10. All homes compare the same 19 reports. Positions here are the ordered recipients of the comparisons. A length, spatial dimension and gravitational potential do not follow. The final law remains open.

## What the observer receives

Use the [single-source preparation](SOURCE.md) at the four intermediate homes. Let their physical release directions be $(a_j,b_j,c_j)$ and their opening signs $d_j,e_j$ in order. The prepared poles are $(e_j a_j,-d_j e_j b_j,d_j e_j c_j)$. Use independent X inputs, including the last receiver. Send X around the ring by ZZ and sender X releases, measuring at the original home. A single terminal sign is read each time.

Let $s_j,h_j$ be the two signs of each handoff, $q_j$ the running product of the $s$ signs, and $Q$ its final value. Define the two marks $L_j=-d_jq_j$ and $D_j=d_j e_j q_j$. Multiply each final X reading by the product of all $h$ and all $e$. For Y use that same correction times $Q$. For Z use only $Q$. Denote the corrected results by $X',Y',Z'$. The reader sees the signed sequence and the terminal test label alone. The apparatus and the full journal include more information, including the prepared questions.

## Why the positions separate

For fixed opening signs, sum over all parity histories. Expectations of X and Y in a complex expression always stand for separate cohorts. For any real function $f$ of the running signs, the relay gives
$$
 E[f X']+iE[f Y']=2^{-m}\sum_q f(q)\prod_{j=1}^m(a_j+iL_j b_j)
$$
for $m$ intermediate preparations. A final X receiver adds a cancelling sign and can be dropped. To see the equality, multiply the [one-step response](SOURCE.md) by its branch probability before passing to the next receiver. The normalization cancels. Transporting the incoming correction through the new parity changes the transverse factor to $e_j(a_j+iL_j b_j)$. The final correction removes the $e_j$. For the longitudinal signs, start at $z=0$. The corresponding probability times $1\pm z$ acquires factor $(1\pm D_j c_j)/2$ on step $j$. Therefore
$$
 E[f(1\pm Z')]=2^{-m}\sum_q f(q)\prod_j(1\pm D_j c_j).
$$
A zero-weight branch contributes zero. The change from incremental to running signs is a bijection. The flat sums here result from multiplying actual probabilities by conditional means. They are **not** a fair-sign assumption about measured parities.

Take $H=E[X']$, $R_j=E[L_jY']$, $W_j=E[D_j Z']$. Summing gives
$$
 H=\prod_j a_j,\qquad R_j=b_j\prod_{k\ne j}a_k,\qquad W_j=c_j.
$$
Assume unit preparations and positive first components. Then $r_j=R_j/H$ gives
$$
 a_j=\sqrt{(1-W_j^2)/(1+r_j^2)},\qquad b_j=a_j r_j.
$$
The second cohort tests two more predictions per pair,
$$
 -E[L_jL_k X']=R_jR_k/H,\qquad E[D_jD_k]=W_jW_k .
$$
No local direction reading enters these predictions. An estimate of $H$ compatible with zero stops this inverse. Without the positive sign convention, reversing both transverse components at any two positions leaves the complete corrected response unchanged. A purely longitudinal pole wipes out the transverse product. Additional interventions would then be needed.

## What was withheld

The [selector](ring.py) received two negative signs on both sizes. The settings therefore put $(2,2,1)/3$ at the first home after departure and $(2,-1,2)/3$ at the third. The other two received X. The placements coincide across sizes, so this experiment checks the refinement at one placement. It does not sample the other three. The branch calculation in [the tests](test_inverse.py) also checks a different placement.

| Homes | $H$ | $R$ in order | $W$ in order | Pair of positions 1 and 3, X | Same pair, parity |
|---:|---:|---|---|---:|---:|
| 20 | 0.461 | 0.452, 0.031, −0.240, 0 | 0.294, 0.001, 0.663, 0.010 | −0.230 | 0.190 |
| 80 | 0.448 | 0.470, −0.016, −0.222, 0.012 | 0.311, 0.001, 0.685, −0.007 | −0.173 | 0.246 |

The [plan](RING_PLAN.md) fixed the test before the first cohort. The anonymous inverse and nine moments were committed before the independent checks. The radii for the 3,072, 1,536 and 512 release cohorts are 0.079, 0.112 and 0.193 respectively, rounded outward. Their simultaneous error probability is at most 0.01 for the 66 means under independent ideal draws per mean. We propagate intervals including the uncertainty of the common denominator. For example, on 20 homes the two recovered Y components lie in $[0.374,1.117]$ and $[-0.651,-0.153]$ rounded outward. The interval calculation does not clip the former at the physical limit. Both signed Y values and both pair tests exclude zero at the occupied positions on both spheres. Every pair and independent local interval intersects its prediction.

## Replay

~~~sh
python -m model.candidate_laws.fold.transfer.ring --workers 4
python -m model.candidate_laws.fold.transfer.ring --held --workers 4
python -m pytest -q model/candidate_laws/fold/transfer/test_inverse.py
~~~

For each sphere the records give the selector and its delivery digest, then signed sums and a cohort digest. Pair order is lexicographic with all X contrasts followed by all parity contrasts. Local sums follow in position order, X, Y, Z. The hash is SHA-256 of ordered batch digests. Each batch hashes the ordered binary SHA-256 digests of 128 full packed deliveries. The first release per batch repeats in reverse service order. These experiments use the native Python Fold service.
