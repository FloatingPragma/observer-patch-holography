# Observer 203 sees the preparation change while a separate pulse keeps its timing

Observers 52 and 40 can prepare two stationary source mixtures whose individual boundary holders see the same local stock and signed-flux probabilities. A second pair also matches the simultaneous sharp stocks of all four holders. On fresh copies of each preparation the six owners then read the entire material stock word, leaving one of 30 sharp outcomes. They park material exchanges and start the same three-face electric field booking. Observer 203 can distinguish the preparations from its signed field even on copies where observer 248 sends nothing. A pulse from 248 adds the same flux history on all 30 outcomes. [Stationary sources and energy counts](../../row_26/tagged_mass_response/released_source/MATCHED_RIM.md) · [Pulse clock and detector](ONE_PULSE.md) · [Signed flux and simulated count banks](matched-pilot.json)

## Preparation, measurement and switching

Use the radius-7,904 aperture of release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The five dressed exchanges on the 52–40 tree fix each word's internal signed fluxes from its stocks and Gauss balance. All other fluxes on the aperture retain their initial records. The launch at 248–251 and detector at 203–200 have no endpoints in the six-owner chamber. The launch always has the same signed current. Use identical exterior stocks and the same clock calibration in all copies.

First measure interior energy on independent copies of the two stationary preparations. For the optical experiment perform a complete sharp stock measurement on fresh copies. It projects the chamber onto its word basis. If $p_w$ is the measured probability for word $w$, the mean energy immediately after this projection, evaluated on the still-booked five-contact source, is $\sum_w p_w H_{ww}$. The source before the projection also contains exchange coherences. These are lost. The following contrasts are differences of the first arm relative to its paired reference. Energy units are native contact units. Signed flux is in thirds of the electric charge unit.

| Matched boundary measurement | Stationary energy contrast before the sharp read | Energy contrast immediately after the sharp read | Mean 52→40 flux contrast | Mean unmarked 203→200 flux contrast on receiver mark 5 |
| --- | ---: | ---: | ---: | ---: |
| Each boundary holder separately | 0.388583940 | 0.105176265 | +0.454230306 | −0.005607782 |
| Joint sharp stocks of all four holders | 0.295213978 | 0.096521959 | +0.418208771 | −0.005163071 |

The post-projection energy is calculated on the five-contact instrument before switching to the optical booking. It gives no energy-conservation claim for that switch. These are successive operations on matched copies. A coherent source evolving simultaneously with the optical field would require a separate joint law and detector.

## Why the same detector gives both results

All four side contacts have equal mean signed fluxes between arms because each leaf stock fixes its incident flux. Only the chamber's central contact has a nonzero difference in expected initial flux. It touches the middle and last faces, and observer 203 reads a seam of the first face. The initial magnetic word is zero on the optical booking. No difference can reach this instrument on its first update. On the second, only the middle face contributes through its single shared boundary with the first face. With update $h=1/3$ and the registered orientations the resulting receiver difference is $-h^4=-1/81$ times the mean central flux contrast. Its own clock starts at mark 3. This gives the two predictions at mark 5 in the table. The replay computes them independently by tracing every branch's absolute flux through the registered generator.

For each pair, independent simulated banks of $2^{20}$ sharp outcomes per arm at receiver mark 5 resolve this change. The 99% intervals are $[-0.006030,-0.005307]$ and $[-0.005470,-0.004747]$ respectively, rounded outward. The calculation includes a weighted Hoeffding bound using the flux span $13/81$ and an allowance for the source's approximate dephasing waits. The interval for each comparison excludes zero. These counts describe a stationary source selected on fresh copies with an explicitly booked measurement and readout.

Now compare each source's clocked flux with and without a mark sent by observer 248. For any word let $X_w$ denote the chart's initial electric and magnetic readings, $d$ the fixed launch increment, $U$ the registered linear kick/drift update and $L$ the signed-flux reader. The change at update $n$ is
$$
LU^n(X_w+d)-LU^nX_w=LU^nd .
$$
The identity holds for all $n$ on this booking. The same conclusion applies to any fixed sequence of common linear updates with a fixed launch and linear readout when the compared samples use the same local clock response. It also gives translation of each arm's entire unmarked distribution by the same constant at each mark. Observer 203's marked-minus-blank readings begin $0,1/9,7/27,253/729$ on every one of the 30 words. This separates information arriving from the source from a change in the propagation of the tagged pulse. Source-conditioned booking or clock calibration, nonlinear propagation, a different physical pilot, or joint source backreaction changes the hypotheses.

The comparison joins the two new source preparations to the same named detector and source region with the readout disturbance accounted for. A gravitational frequency shift or bent bearing still needs a physical pilot and material clocks with an independently established relation to that source. [Portable verifier](matched_pilot.py)

Run `python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.tagged_clock_survey.matched_pilot` from the research repository root. Adding `--archive ROOT` reacquires both the twelve material neighbourhood rows and the optical aperture from the same mounted run.
