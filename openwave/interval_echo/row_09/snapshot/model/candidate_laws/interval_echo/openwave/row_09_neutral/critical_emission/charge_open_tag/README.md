# A light release with an independent charge balance

On the powered 23- and 45-dimer guides, the excited parent gave more joint low-frequency and charge-zero records than either the cold parent or the severed source. An observer read the parent's lower exchange level. Three independent total-load pointers then read the parent and the two dimers on opposite sides of the opened link. The link carried both charge signs into the receiving aperture, with the opposite sign in the complement. The same physical frequency probe acted on both signs and on the charge-zero branch. Its outcome is included in the original-launch denominator. [Protocol](PROTOCOL.md) · [Complete probabilities and records](results.json)

| Parent-ground followed by the original light-frequency label | 23 dimers | 45 dimers |
| --- | ---: | ---: |
| Zero aperture charge, excited parent | 0.0008405862 | 0.0002454945 |
| Zero aperture charge, cold parent | 0.0008167907 | 0.0002232940 |
| Source cut, excited parent | 0 | 0 |
| Either specified nonzero aperture sign, with either clock outcome | $3.65984\times10^{-7}$ | $3.92286\times10^{-7}$ |
| Lower excess of the pre-opening light contribution above cold and cut controls | $2.30739\times10^{-5}$ | $2.18119\times10^{-5}$ |

The first four rows are probabilities computed on the complete finite outcome law. The last row propagates simultaneous 99% binomial intervals from $2^{42}$ seeded draws per arm through the coherent leakage bound. The two primary draws have 3,696,963,922 and 1,079,673,267 zero-charge tags, compared with 3,592,311,199 and 982,063,491 cold-control tags. The draws from the computed probabilities illustrate their finite-count resolution. The clock can also detect an independently injected packet with the parent link cut. That control has a different recorded initial parent. At half common link duty the light band has no positive line and the joint trace stays below the false-tag bound.

Omitting the parent level read preserves the calculated charge-zero light excess over cold and cut. The same contact and aperture then give lower excesses of $1.31900\times10^{-4}$ and $1.65878\times10^{-5}$ per original launch. This control uses the same local charge pointers and clock. It tests whether measurement of the parent level could have created the observed light excess.

## The two charge records and their native contact

The only altered link crosses into the last two dimers. It joins ports 1282 and 1272 on the short guide, and 2688 and 2693 on the long guide. The full native dwell replaces the guarded dwell in the final link layer. The final probe dimer remains balanced in every charge branch. Let $D$ project onto an unlike load pair on the opened contact. The link matrix on the unlike words is $32.5I-X/2$. Relative to its guarded diagonal pulse, duration $t$ gives the operators $I-(1-\cos(t/2))D$ and $i\sin(t/2)\,\mathrm{SWAP}\,D$ on the stay and exchange continuations.

The two independent pointers resolve the charge pairs $(-2,+2)$, $(0,0)$ and $(+2,-2)$ at the adjacent dimers, in receiving-aperture and exterior order. The same calibrated pointer also reads the parent's total. The link exchanges only the two actual rails. The rest of the material and the pointer stock retain their initial totals under the guard and reversible routing. Therefore the charge-zero record balances the entire material partition on the same trial. The charge calibration refers to the signed material load above the matched stock. [Ternary native pointer](../cycle_energy/interface_tag/README.md) · [Checked source and meter addresses](measure.py)

The aperture's last dimer stays at two loads under the intradimer swaps and diagonal guarded phases. The 19 or 41 remaining guide dimers outside the parent, opened-link pair and probe retain 38 or 82 loads exactly. The terminal complement adds the upstream opened-link dimer to this fixed count. All ports outside the guide and routed instruments remain in their prepared stock. A routed pointer returns the intermediate ports and retains its own total while recording the two reference-rail alternatives. The independent pointer reduction decodes each instrument's own charge bits and compares them with the direct sum of its physical rail words on all 24 local preparation and continuation cases. The direct sum of the resulting complete guide word is 46 or 90 in every case. An inconsistent complement charge is rejected by the balance check before the clock record is credited. [Independent rail-word and corrupted-record checks](test_measure.py)

## Why the temporal hit requires a light component

On the zero-charge continuation the subsequent guarded calendar and phase applied to the last dimer give a linear Majorana time-aperture operator up to parity. There is one positive line below the original independently read light cutoff on each guide. The annihilator for that line contributes $A_L$. Since normalized linear creation and annihilation operators have norm equal to the Euclidean norm of their mode coefficients, all the remaining terms have joint norm at most the sum of those two norms. Call that sum $B$. If $K_0$ is the zero-charge read operation, then $\lVert K_0\rVert\leq 1$ and

$$\left\lVert A K_0-A_L\right\rVert
\leq B+\lVert A_L\rVert\left(1-\cos(t/2)\right).$$

This compares the observed zero-charge tag with the light contribution on the parent-ground branch immediately before altering the link. The bound also allows light amplitude generated by the read itself. It yields positive excesses over the largest cold and cut light upper bounds on both lengths. The code separately bounds the light contribution in the measured zero-charge branch after opening. An ordinary contact-energy clock on the same calibrated modes gives positive cycle-average energies in $[0.06640310,0.06658988]$ and $[0.03360268,0.03395899]$ native units. Both intervals are below the independent cutoff near $0.097$. [Ordinary calibration and its source](../cycle_energy/README.md)

When the aperture reads nonzero, the inner affected dimer is $00$ or $22$. Its incident phase acts on the unchanged last dimer, so the latter still has a two-level native clock. With either sign its positive spectral line is at 1.37155 native energy units. An independently specified upper-level standard gives target-port probability 0.500977 when this line is selected. The light label has the predicted small finite-window leakage on those signed stocks. On the long guide the archived draw includes six light-label hits in each signed branch. The same conditional clock operator accounts for them.

Enabling and disabling the added exchange has zero mean incremental switch work at each toggle. Initially the exchanged words are orthogonal to the guarded input, and exchange commutes with the retained link diagonal. Charge projection also sends the exchanged continuation into disjoint recorded bins. The original periodic drive still does work at its switches. The established mode–reference work at the first switch is about −20.293 and −20.790 units. The pointer and temporal controls are supplied measurement operations. The clock resolves a light mode contribution on the jointly charge-balanced record and leaves any remaining mode occupancies unresolved. This finite result concerns the driven material and the stated aperture. Unpowered release, an independently derived medium and a common candidate with the current OpenWave pin have separate requirements.

From the repository root, run the following commands. The first rebuilds the calculated outcome law and checks the archived count bank. The second builds an independent full rail-word clock for four dimers and compares every parent, signed-amount and clock outcome.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
pkg=model.candidate_laws.interval_echo.openwave.row_09_neutral.critical_emission.charge_open_tag
.venv/bin/python -B -W error -m "$pkg.measure"
.venv/bin/python -B -m pytest -q --pyargs "$pkg.test_measure"
~~~
