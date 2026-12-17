# A finite preparation for modular flow on all seven positions

**2a · What can be prepared?** On the [same local comparison](dial_clock.md), one receiver’s averaged hit fails to generate the entire observed return through 100 modular units. Selecting among the seven hits and waiting at most 48 returns gives a reference whose modular action at ten agrees with the observed action on **every comparison in the seven-position algebra**. With a signed pulse on this prepared reference, holder 2 reads .116025 after three returns. Reversing the phase predicts .135821 and omitting the pulse gives .141525.

**2b · Which clock is shared?** These seven observers can use one such preparation to compare all their integer returns. The allowed positive durations form the interval \([t_*,\infty)\) with **\(9.7095370575<t_*<9.7095370576\)**. The accepted hit probabilities are unique for each feasible duration through ten. The same guide permits different calibrations. This result fixes neither a duration selected by nature nor the relation to proper time. Interpolation between the measured returns depends on how the phases are lifted.

[Construction and certificate](pace_clock.py) · [Numerical receipt](pace_clock.json) · [Independent checks](test_pace_clock.py) · [Finite identities](PaceClock.lean) · [Physical apparatus](axis_words.py)

## What the observers use

Entry 1235 of the registered Level 202 guide, campaign 20261213-v4-r13952-01, release 20261203-electric-seams-v1, seed 2026120202, shot 0. The mounted manifest SHA-256 is **da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07**. The archive gives the guide. All detector rates are simulated follow-ups. Use the balanced exterior, zero initial active flux and the equal coherent superposition of the twenty arrangements of the two neutral labels. The positive visitor starts at 7. These assumptions give the seven-position sector. A hit at a named holder projects to a single vector there.

The local terminal questions use the last incident contact as in [the seven-clock comparison](dial_clock.md). Use the 21 folded phase differences at 5, which has the smallest spectral error bound. For every holder fit a constant and twice the 21 cosines to the 1,024 conditional return rates from offsets 24 through 1047 after its hit at return two. Each nonconstant coefficient is \(W_{hi}W_{hj}\), where \(W_{hi}\) is the spectral weight of mode \(i\) at holder \(h\). The product of the six coefficients incident to \(i\) equals \(W_{hi}^5\prod_j W_{hj}\). Taking fifth roots and normalizing gives the row. The measured triangle incidence aligns the modes in decreasing weight at 7.

One supplied phase convention resolves the global conjugation ambiguity. Apply \(+i\) on visitor presence, coherently, one return after a hit at 7. Read presence there one return later. The two predicted rates are .562409 and .062598. The calculation gives .562409. The programmable phase, choice of detector, conditional selection and classical delay probabilities are apparatus. All propagation between these operations uses the same unmodified return.

## Preparing the example at ten

Choose the test site using the first probability column. At return two keep the copy only on presence there. Acceptance is .045871. The second column is the distribution among successes. To obtain it, divide each intended share by the measured hit probability at that holder and normalize. Values below are rounded. Use the [full probabilities](pace_clock.json) for replay.

| Site | Holder | Proposed | Accepted |
| --- | --- | ---: | ---: |
| 1 | 1370901816 | .026694 | .263954 |
| 2 | 1370901768 | .072048 | .107871 |
| 3 | 1370899716 | .012951 | .005477 |
| 4 | 1370899719 | .005250 | .008744 |
| 5 | 1370899718 | .284146 | .193575 |
| 6 | 1370899724 | .596941 | .406662 |
| 7 | 1370899760 | .001970 | .013716 |

After the hit draw an independent delay between zero and 48 returns. Make no intermediate visitor measurements. Pool outcomes across both choices without conditioning the delivered reference on the chosen site or delay. This reference is on the seven-position comparison algebra. Keeping and resolving the full preparation journal defines a different comparison.

To determine the wait probabilities, form the 43-row matrix \(M\) whose column at delay \(n\) contains one followed by all cosines and sines of \(n\) times the folded differences. Solve \(Mq=e_1\) with \(q\) nonnegative. A common wait then erases all off-diagonal terms in the return basis. The receipt supplies a numerical solution and a linear combination of nonconstant rows strictly positive through delay 47. In 140-bit intervals the correction \(M^\top(MM^\top)^{-1}(e_1-Mq)\) gives an exact solution with each entry above .00024. Every coherence of the mixture before waiting is nonzero at ten. The positive linear combination therefore excludes every shorter independent wait. This minimum concerns the largest allowed delay. It does not minimize the number of distinct delays or cover delays correlated with the chosen site.

## Why the duration range is sharp

Use \(U^\dagger A U=\rho^{it}A\rho^{-it}\) on the full matrix algebra generated by the seven-position comparison. The two implementing unitaries must differ by a scalar. Thus the faithful reference commutes with \(U\) and is diagonal in its simple spectrum. Let \(\phi_i\) be the relative phases in \((-\pi,\pi]\), with \(\phi_1=0\). The accepted hit probabilities \(p\) satisfy
\[
 r=W^\top p,\qquad
 x_i=2\pi k_i-\phi_i,\qquad
 r_i=\frac{\exp(x_i/t)}{\sum_j\exp(x_j/t)} .
\]
Here \(k_1=0\) removes a common shift. Waiting preserves this diagonal even if correlated with the chosen holder. Conversely a nonnegative \(p=(W^\top)^{-1}r\) suffices by the finite independent wait. This criterion concerns classical mixtures of local hits and free waits. Additional coherent preparation operations would require their own feasibility test.

For \(t\le10\), the ratios \(r_i/r_j\) lie between the extreme row ratios \(W_{hi}/W_{hj}\). Their log magnitudes are below 3.3, so each \(|k_i|\le6\). The pairwise bounds on inverse duration leave 2,100 candidate lifts. Interval subdivision excludes a box whenever one component of \((W^\top)^{-1}\exp(x/t)\) is strictly negative throughout the box. For the sole survivor \((0,0,0,-2,0,1,0)\), the seventh entry decreases through zero in inverse duration within the quoted bracket. All entries are strictly positive on the longer-duration side beyond the bracket, checked through inverse duration zero. At the endpoint the seventh accepted probability vanishes. At 100 the zero lift gives another preparation as well.

## What the checks decide

The inverse sees terminal probabilities and the signed pilot. An independent propagation using the exact exchange blocks and interval eigenvectors checks reconstructed angles within \(10^{-12}\), row entries within \(10^{-10}\), positivity and the sharp lower endpoint. The numerical bracket concerns this registered law. It is not a precision claim for finitely many experimental shots.

At ten the normalized numerical proposal after actual hit selection and the normalized delay distribution each differ from their exact targets by less than \(5\,10^{-10}\) in one-norm. Thus their delivered reference differs by at most \(10^{-9}\) in trace norm. The exact least eigenvalue exceeds .0493. The logarithm integral bounds the difference of logarithms by \(10^{-9}/.049\) in operator norm. Integrating the difference of the two exponentials and accounting for both sides of conjugation gives a return error below \(4.1\,10^{-7}\) on the operator unit ball. This bound covers implementation of the recorded probabilities on the tested law.

The [tests](test_pace_clock.py) independently propagate the delivered mixture, take its logarithm by diagonalization and check the return action on all 49 matrix units. The held measurement uses a fresh copy per station. Apply the phase at that station to the pooled reference and measure there three returns later. Expanding the pulse \(I+(i-1)P_h\) gives the prediction
\[
 (1+2|a_3|^2)b_0+2\operatorname{Re}((i-1)a_3\overline{b_3}),
 \quad a_n=\sum_j W_{hj}r_j^{-int},\quad
 b_n=\sum_j W_{hj}r_j^{1-int}.
\]
The phase common to all modes cancels. All seven independent 140-dimensional readings pass within \(10^{-8}\). Thirteen additional signed timing tests on separate local hits pass too. Selecting a uniform mixture instead gives one seventh at every holder. These controls test the chosen preparation and sign even though the untimed guide is unchanged.

## Replay from RER

~~~sh
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -B -m "$m.pace_clock" | cmp - "$d/pace_clock.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_pace_clock.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/PaceClock.lean")
~~~
