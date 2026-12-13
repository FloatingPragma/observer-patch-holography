# Does the moving charge carry the reading that cost 3.419 units?

**The mean transferred charge is identical with and without the angular excitation. Recovery of the prepared word differs at both intermediate exposures.** At half exposure T gains half a negative charge on average. T recovers the angular reading with probability .06640 to .06642 and the loaded reference with probability .0086804 to .0086808. Both reach unit probability in the full transfer calculation.

[Charge and word detectors](weak_transfer.py) · [Independent expansion of both columns](test_weak_transfer.py) · [Moment tests in Lean](WeakTransfer.lean) · [Matching local work](WEAK_SPLIT.md) · [A different charge clock and current](RATE.md)

## Two paths with equal stationary prices

Use the [balanced deposits](WEAK_GRADIENT.md#opening) at footprint 79044661257994 on fresh copies of `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752999 starts with the uniform D,L after the [single delivery](WEAK_SPLIT.md#deliver-the-charge-first). Repeat after the local conversion at R and the lower-line selection including the supplier, retaining the U,L,L column produced by the sharp triple. These openings have identical charge and load, with an independently measured difference of **3.4171 to 3.4206 neutral exchange units**. T 1553752644 holds one uniform D. J and the other suppliers keep their records.

In either opening a complete transfer restores uniform D at R, reproduces the input at T and sends one additional negative charge to T. The initial and final stationary field prices both equal 33/16. Compare two paths, each starting at R and ending at T.

| Intermediate owners in order | Face circulation of the write | Mean radiation on complete transfer | Vacuum amplitude $\eta$ |
|---|---|---:|---:|
| 1553752996, 1553752664, 1553752688 | −9, 6, 3 | 1/2 | .900073 |
| 1553752996, 1553753016, 1553752968 | 9, 3, 0 | 1/2 | .883838 |

The [two-band calculation](WEAK_GRADIENT.md) divides each transverse energy by its oscillator spacing. The vacuum amplitude is the exponential of minus half the total occupation. The routes give different occupations even at equal total energy. At successful word recovery the same flux change occurs on every term. The field factors from the word there. On other outcomes all fields are retained in the charge test.

## What R and T operate

Match the twelve logical slots. For each pair bring the R slot along the path by full swaps to the last contact, turn that exchange through exposure $t$, and undo the approach. Present the required local slots by internal permutations and undo them. Each full swap writes the signed difference of the two charges. The identity arm restores everything. The exchange arm transposes the endpoint pair and writes the same signed amount on all four links, restoring even occupied relays. Park all other operations including field advance during this series. This is a supplied sequence of twelve routed pulses. It costs routing operations, and $t$ is the common setting on each last contact. It measures no free flight time between R and T.

Denote the complete signed transpositions by $S_i$. They commute since their slot pairs are disjoint and the link translations add. Put $K=\sum_i(I-S_i)/2$. The joint pulse is $\exp(-itK)$, with stay amplitude $1-p$ and transfer amplitude $p=(1-e^{-it})/2$ at each slot. A neutral unequal pair on an isolated contact gives full exchange at $\pi$, half at $\pi/2$ and a quarter at $\pi/3$. These are the supplied settings in that calibration. Measure $K$ on separate copies by reading the odd flag of each conjugated transposition and counting the total $n$. This counts the exchange contributions under the common command. The preparation energy and the physical work of the routing switches are separate.

1. T reads its net electric cut, subtracts its original one negative, and compares with R. All reports from −1 to 2 count. At a given slot the contribution after the pulse equals the initial T contribution times $1-|p|^2$ plus the R contribution times $|p|^2$ in expectation. The interference term vanishes since the entrance has sharp total charge at each end. Summing gives $\sin^2(t/2)$ for both openings.
2. On fresh copies ask whether R recovers its uniform blank and T the prepared column, including the angular selection for the excited input. Count every other outcome as failure. Read the vacuum bit as well. The material recovery probability sums both values of that bit.
3. For an independent forecast start from the two stationary placements. Use a control with amplitudes proportional to $(\eta,1)$ for hold and complete transfer. Project the outgoing field onto its transverse vacuum and read one control sign. The success probability for either sign is $\eta^2/(1+\eta^2)$. With an extra path record, the same selection leaves an equal mixture. Use its total odd counts to predict recovery before inspecting the direct bank. The two coherent signs test which phase information the counts carry. The supplied amplitude uses the calculated field overlap.

## Why the charge can arrive by itself

Average over all subsets of $k$ transferred slots. Write $a_k$ for the amplitude of the target word with the common field translation removed.

* After local conversion, all three singles must move and the T double must move back. All other slots are vacant. Any triple is covered in $\binom{k}{3}/\binom{12}{3}$ of the subsets. The uniform T double adds the factor $k/12$. The average acts as this scalar on every triple, preserving arbitrary angular amplitudes and a retained reference.
* Before conversion, L must move. Both doubles must cross or both must stay. For a fixed subset there are $k[k(k-1)+(12-k)^2]$ successful assignments out of $132\cdot12$. Each has the same input and target weight.

The complete material amplitude is $\sum_k\binom{12}k a_k p^k(1-p)^{12-k}$. In the two cases it is
$$
 A_{\rm angular}=p^3(1+3p)/4,\qquad
 A_{\rm loaded}=p(11-19p+20p^2)/12 .
$$
Thus the angular recovery probability begins at order six even as the excess charge starts at order two. The phase of the loaded return matters too. Its probability actually decreases between the first two settings.

| Opening | Pulse | T mean excess | Forecast from marked copies | Direct material recovery |
|---|---:|---:|---:|---:|
| D,L | $\pi/3$ | .249999 to .250001 | .0507809 to .0507816 | .0507810 to .0507815 |
| D,L | $\pi/2$ | .499999 to .500001 | .0086804 to .0086807 | .0086804 to .0086808 |
| U,L,L | $\pi/3$ | .24998 to .25002 | .004635 to .004642 | .004633 to .004644 |
| U,L,L | $\pi/2$ | .49998 to .50002 | .066394 to .066419 | .066400 to .066412 |

Each interval covers the two route intervals at the displayed precision. At $\pi$ both direct recovery intervals lie above .99999, with the vacuum probability separately equal to $\eta^2$. The [other release](WEAK_WHOLE.md) keeps the local interactions active. It has different current predictions.

## A phase test independent of the zero of price

The product of all twelve swaps has eigenvalue $(-1)^n$ at count $n$. It takes the input exactly to the target with the displaced field. Thus for the marked mixture with probabilities $w_n$ the forecast is
$$
 |A(t)|^2=\left|\sum_n (-1)^n w_n e^{-int}\right|^2 .
$$
Both placements give the same diagonal probabilities. Indeed the full swap commutes with every count projector, and translating the initial field alone commutes with every swap. The same argument for the cross term gives $(-1)^n\eta w_n$ between the two stationary placements. In a diagonal return every history restores the charges and has zero net translation on this path. Expanding the material amplitudes therefore predicts the following distributions starting at zero, with the remaining bins through twelve empty.

| Opening | $w_n$ | First contrast on route one | First contrast on route two |
|---|---|---:|---:|
| D,L | $(13,14,11,10)/48$ | −.412537 to −.412530 | −.405096 to −.405089 |
| U,L,L | $(5,18,24,14,3)/64$ | −.00010 to .00010 | −.00010 to .00010 |

For contrast $m_j$ take half the difference of the means of $n^j$ for the positive and negative signs. Their probabilities are $w_n(1\pm(-1)^n\eta)$. The angular data give $m_1=m_2=0$ and $m_3=-3\eta/16$ in the exact calculation. An arbitrary common offset and nonzero rescaling preserve both zeros and multiply the third contrast by the cube of the scale.

Even the finite readings exclude a shared spectrum of at most three values for this generator. On both paths, in millionths, $m_1<100$, $m_2>-1200$ and $m_3<-150000$. For three values $x,y,z$ between zero and twelve, normalization makes $m_0=0$. Expanding the cubic with these roots forces
$$
 m_3=(x+y+z)m_2-(xy+xz+yz)m_1 .
$$
The right hand side is at least $-36(1200)-432(100)=-86400$ in the same units. The [Lean check](WeakTransfer.lean) verifies the recurrence at exact zeros, the offset calculation and the last interval exclusion. The [tests](test_weak_transfer.py) bind the intervals and independently compute the odd law from the number of unlike pairs.

A model of just two locations with one amplitude each can fit the mean charge motion. It cannot describe these joint records with the same generator. The vanishing angular response of the mean exchange count to a relative phase would also miss a complete transfer. Assigning an infinite inertial mass from that zero would therefore be unwarranted. The test leaves the mass of a freely propagating charged particle open.

## Reproduce

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_transfer`. Seed 79044661258067 uses simulated aggregate banks with $2^{59}$ original starts per setting for D,L and $2^{73}$ in $2^{59}$ blocks for U,L,L. Each bank includes preparation failures and any control rejections. Conditioning on $N$ accepted starts, bound a mean of range $D$ by $D(\sqrt{\log(8192/.01)/(2N)}+10^{-9})$ on either side. Use ranges $12^j$ for the moments, 3 for excess charge and 1 for recovery. For the forecast use range 2 per quadrature, add the two errors in Euclidean norm and square the bounded magnitude. The union bound gives at least 99% simultaneous counting coverage on the ideal settings. The predictions compare separate simulated banks from the same model. They test the detector identities and do not supply a laboratory mass.
