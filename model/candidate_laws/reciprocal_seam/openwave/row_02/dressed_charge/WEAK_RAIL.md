# Can the negative delivery carry a private input into the weighed line?

**Yes, on a prepared chamber with two exposed slots.** A receives the inserted lower, measures **2.20942 to 2.21436** neutral exchange units above the resting preparation and compares its current signs to R's private reference. The correlation score lies between **2.8246 and 2.8316**. Keeping the input slot in an unread record gives **1.4105 to 1.4172** with the same work. The classical bound is 2. Both field settings give a worst-input recovery probability above **1.0085%** with a calibrated filter.

[Simulation](weak_rail.py) · [Counts](weak_rail.json) · [Independent replay on the labelled words](test_weak_rail.py) · [Survey without energy selection](WEAK_COLOUR.md)

## Two paths with equal exterior records

Use the [same settled records and quiet reverse route](WEAK_COLOUR.md#a-balanced-arrival-on-the-full-aperture) at 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R = 1553752691 and A = 1553752664 agree on the records through H = 1553752688. The archive fixes the contacts. This experiment supplies coherent routing, shutters, line tests, spin analysers and preparations on fresh replicas. The choices of gates and directions were explored on the model before simulating counts.

* At R put one L and one vacancy on two rails. The two possible orders carry a qubit. Prepare equal amplitudes for L first with reference zero and L second with reference one. Only R keeps the reference. In the control R also copies the orthogonal slot index to a separate register before delivery and ignores it.
* At A orient the ground colour wedge with the constant and the two projections of slots 0 and 9 on the slow adjacency eigenspace. Normalize. Prepare D uniformly on the remaining nine places. Test once that **both** slots 0 and 9 are vacant, without learning any other placement. Count failures. This test takes place at the delivery event, after the initial part of the clock exposure.
* Route the first slot through the sixteen registered exchanges to 0 at A. Put the second at 9 through R–H, H–A, R–H, using H's same slot three times. Return the local port permutations. These bookings run on both input orders. Park all other operations including field steps during the route. No controller records the intervening labels or flux. An apparatus retaining such a record can decohere the comparison.

H's second operation sequence restores its initial slot. R ends with the same colour and vacancy in both cases. The primary R label visits H, A, H, A, so the final two steps of that label cancel in its signed current. The secondary R label visits H and A. Changing the rail therefore leaves **each** link increment fixed, including transverse components. The simulator checks every stock and flux through the native full exchanges. The total increment is the same gradient as in the one-slot survey.

## Which signal survives?

For a sorted colour triple $T$, ground amplitude $b(T)$ and location $l$ of L, the two unnormalized columns after projection on uniform D are
$$
 f_j(T,l)=\frac{7}{\sqrt{9\cdot8}}\,b(T)\,
 \mathbf 1_{T\cap\{0,9\}=\varnothing}\mathbf 1_{l=j},\quad j=0,9 .
$$
Seven D placements avoid both slots. They have amplitude $1/3$ before insertion and overlap $1/\sqrt8$ each with the uniform D output. A measures this flag and the angular four. Within that flag use the **second** simple four-dimensional line of the [integer certificate](WEAK_COLOUR.md#identify-both-lowest-lines). Write $M=B^\dagger[f_0,f_9]$ in any orthonormal basis $B$ of that line. The line test is supplied. The independent survey first found the frequency without this filter.

The first line is uniform in $l$. Averaging over $l$ makes the two columns identical, so no successful filter there can preserve an arbitrary input. On the second line the eigenvalues of $M^\dagger M$ are .01010885 and .01064674 to eight places. The tests also sum both columns and the current arms over all 95,040 configurations of the five individually labelled stocks. The index of this line refers to the uniform D test throughout.

Use the [current analyser](WEAK_MOMENT.md#what-a-measures) with a phase on the **negative single** alone. Normalize the projected imaginary skew matrices to signs. Use slow $X,Y$ at pole 10 and the perpendicular from pole 0, and fast $F$ at pole 10. The two readouts are $Z_A=FX$ and $X_A=FY$. The slow signs anticommute. Both commute with $F$. Include both fast outcomes, multiplying signs. These are joint angular measurements. The replay checks the matrices on the whole line to $10^{-11}$.

To supply a deterministic measurement after the common acceptance flag use the [coherent probe reflections](WEAK_POLARIZATION.md). Each raw return amplitude exceeds $\sin(\pi/402)$. Attenuate its good arm to that amplitude and use 100 reflection pairs. The angle reaches $201\pi/402$. This construction requires reversible coherent probes and ideal line projectors. All accepted arrivals count, including either sign. No settings enter the arrival test.

## Joint work and sign records

Use the same [matched timing addresses](WEAK_COLOUR.md#blind-scan) and field and dimer standards. On acceptance the blank and final lines have sharp frequencies. Thus the clock factor is common to both columns and factors out of the sign comparison. Read the clock on every accepted trial, with no frequency cut. Conditional on $n$ accepted copies, simulated sign and bin counts are independent multinomial draws. The seed fixes the replay. The clock gives an exchange difference above the neutral preparation on A's declared exposure. A common per-stock price cancels.

R picks uniformly from $(Z+X)/\sqrt2,(Z-X)/\sqrt2,Y$ on its private reference, A independently from $Z_A,X_A$. For the first two settings at R add the first three product means and subtract the fourth in row order. For fixed local signs the result is $a_0(b_0+b_1)+a_1(b_0-b_1)=\pm2$. Any mixture independent of the settings obeys the same bound if each reader uses only its local setting. The trial is a calculation with specified local instruments. The assumed isolation of those instruments is essential.

| Field work | R kept slot copy | Arrivals out of $2^{34}$ | Clock bin | Score interval |
|---|---|---:|---:|---:|
| 0 | No | 178,291,285 | 11535 | 2.82465–2.83105 |
| 0 | Yes | 178,273,460 | 11535 | 1.41071–1.41711 |
| 1/9 | No | 178,305,159 | 13080 | 2.82512–2.83152 |
| 1/9 | Yes | 178,297,483 | 13080 | 1.41058–1.41697 |

## Recover every input

On unmarked trials the successful map has one coherent column per input. The exterior records and pulse shapes are common. The acceptance probability on the entangled test is $p=\mathrm{tr}(M^\dagger M)/2$. The reference conditional on acceptance is $(M^\dagger M)^T/(2p)$. Its three orthogonal sign means form a vector $r$. Consequently
$$
 \lambda_{\min}(M^\dagger M)=p(1-\|r\|).
$$
R uses the arrival fraction and all three sign totals. In each mean with $n$ observations allow $\sqrt{2\log(128/.01)/n}$, and half this error for each arrival fraction. Add the errors to the absolute means before taking the norm. This gives lower bounds .01008545 and .01008555. The 16 product means, 12 reference means and four rates cost at most .005 in total Hoeffding error probability. The eight single-tone histograms use the [peak reader](WEAK_SURVEY.md#a-bound-without-a-supplied-peak-list) with at most $.01/(64N)$ per bin. A union bound gives at least 99% simultaneous counting coverage under the declared instruments. It excludes calibration drift and preparation uncertainty.

Round joint setting and sign probabilities to twelve places before the draw, leaving the last cell as the remainder. For the first four setting pairs each probability vector changes by at most $2\cdot10^{-12}$ in sum of absolute differences. For any one of the three reference directions, including the last eight cells, the corresponding bound is $15\cdot10^{-12}$. Dividing twice those errors by the respective setting fractions (one sixth and one third, up to the stated errors) gives less than $10^{-10}$. Include that margin on each signed mean.

With $G=M^\dagger M$, supply at R the contraction $\sqrt{\lambda_{\min}(G)}\,G^{-1/2}$ before the route. The accepted map scales an isometry by $\sqrt{\lambda_{\min}(G)}$. Its success probability includes the filter refusal. The replay checks that $Z_A,X_A$ on the resulting columns act as $Z,X$ on the input, including a complex phase. The filter uses the calibrated matrix. The score trials omit it. The marked control has two incoherent alternatives and loses the off-diagonal part of the reference. Its arrival rate alone would overstate what can be recovered.

The result identifies a recoverable signal on a prepared net negative line. This apparatus can encode information through slot placement. Charge, angular signs and the measured insertion work leave other encodings and charged families possible. A free recoil calibration and particle identification remain open.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$p.weak_rail"
python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$p.test_weak_rail"
~~~
