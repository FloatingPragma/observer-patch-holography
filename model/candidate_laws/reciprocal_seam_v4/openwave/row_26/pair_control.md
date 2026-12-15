# Two endpoint readings on the same pair of guides

**2a · Separate copies miss a finite response.** The compact launch gives zero displacement at both endpoints. On the *same* two paths the ordered real correlation at 0→7 changes from −.006103516 on the blank to −.006978726 at unit drive. This residual shrinks under the [collective scaling](mark_limit.md).

[Finite predictions](pair_control.json) · [Calculation](pair_control.py) · [Native checks](test_pair_control.py)

## The two settings

Use the [signed launch](mark_limit.md) of width 1/80 with N=160 sweeps per unit and a shorter interval. On each [40-holder path](../row_28/guide_current.md) count two continuing writes per AB sweep. Set m=.475+n/160 at sweep n. The supplied primitive g is nonzero at 3,4,5. Choose one early stop 0 or 1 and one late stop 7 or 8. At each stop choose independently a uniform tap among 18,19 on E and 18…21 on D. Apply the D signs +,+,−,− to the corresponding settings. Use fresh launches for each trial. All outcomes count.

For one path call the selected early and late X observables A and C, with free propagation included. Use **the same type of setting on both paths**, with the following alternatives.

* Measure A projectively and multiply the sign by the later C sign. The mean reads \(P=(AC+CA)/2\).
* Choose an independent fair sign j at each early tap. Apply \(\exp(+\mathrm i j\pi A/4)\) and multiply j by the later C sign. Averaging reads \(Q=(AC-CA)/(2\mathrm i)\).

Multiply the two paths' answers **within a trial**. Average, then subtract the second setting from the first. Since \(AC=P+\mathrm i Q\), multiplying this difference by eight recovers \(\operatorname{Re}\langle J(a)J(b)\rangle\). Each endpoint's random signed tap pair has operator \(J/\sqrt8\). The preparation, local interventions, phase calibration and placement between free writes without extra evolution are supplied. The two settings explicitly account for the early disturbance.

At 0→7 the projection term alone, after multiplying by eight, is −.003051758 on the blank. Adding the kick term with the wrong sign gives zero. The code also evaluates the ordered operator directly, allowing the early flip to send a second mark down either path. On the signed launch versus the blank, absolute error below .000025 per raw mean resolves the change above, since subtracting two settings and two preparations costs at most 32 such errors. These are simulated frequencies without a sampling claim.

## What survives on K paths of each kind

Let b be the squared pulse norm before normalization (.11687716), W the blank real endpoint correlation and V that of the normalized pulse component alone. On K independent pairs with common hidden sign and equal load t/K, cross-pair products vanish at these stops since the centred first difference of g is zero there. Testing two independently prepared pairs with the shared sign therefore sees zero even when each copy has unit load. The within-pair contribution to the collective covariance is

\[
 C(t)=\frac{N^2}{4\pi}\frac{W+(tb/K)V}{1+tb/K},\qquad
 |C'(0)|\le \frac{4bN^2}{\pi K}.
\]

Here both |W| and |V| are at most eight. Across the four stop pairs, combine the derivatives of log|C| in the order (0,7), (0,8), (1,7), (1,8) with signs +,−,−,+. The result is **+.08768138/K**. Separable endpoint gains cancel. This is a small finite detector control at different marks from the [longer clock comparison](clock_rectangle.py). It measures neither a proper elapsed time nor an area response.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.pair_control` from the repository root.
