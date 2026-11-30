# What remains after the coherent gateway exit

Both simulated stations read a strong spatial fringe on all **197 eligible exits** before either location is recorded. The stations then use a separate cohort to send the same exit preparation through a fixed retained comparison to a further archived clear port. That comparison carries **half the earlier position contrast** to the new port. When the receiver-side starting location is recorded, the forward hop probability agrees at one half for either launch phase and either first sign. This establishes coherent output from the supplied exit and a finite rule for what its position difference does on the next retained contact. [Design](DESIGN.md) · [Complete records](records.json.gz) · [Earlier exit counts](../gateway_exit_fringe/README.md)

The runs cover the same 240 held USB donors. The 43 original gateway and exit refusals remain explicit. A further 15 of the eligible exits lack another archived clear neighbour at the receiver, leaving 182 fixed onward contacts. The new port is picked from the peer's archived sector word before the experiment. Both observers retain every gateway sign and stay, the exit-location result where copied, the subsequent cross sign and the terminal address. Calibrations, cohorts and conditional denominators are saved.

| Compared reading | Result |
| --- | --- |
| Magnitude of the retained late sign fringe at opposite exit quadratures | Simultaneous 99% lower bound above 0.94230 at both stations on every exit |
| Fringe compared with earlier local clock line counts | Largest point residual 0.000334 |
| Late quarter-turn phase or copied exit location | No resolved late fringe |
| Complementary zero-path setting | Earlier position contrast predicts the new first-sign-weighted sign contrast, including its sign |
| Fixed onward comparison to a third archived port | Resolved carried position contrast on 165 of 182 eligible routes |
| Far position contrast compared with half the prior exit contrast | Largest point residual 0.000739 |
| Registered fresh-comparison delivery at the onward contact | Zero new-port arrivals |

In the copied-position arm, all four combinations of first sign and launch phase have forward probabilities within the counting intervals of one half. The largest point departure from one half is 0.001343. The two remote simulated stations use separate seeded count banks of $2^{27}$ original starts per setting. The late phase plate has its own path-reference calibration. The old and new 99% intervals jointly cover the forecast and response at at least 98% by the union bound. [Acquisition and derived checks](measure.py)

## The finite implications on these detector records

Write $f=\langle\psi,R\psi\rangle$ for the local turn overlap of the incoming marked orbital. The two supplied exchanges with relative exit phase $\phi$ give two outgoing marked rays proportional to $a=(\psi-e^{i\phi}R\psi)/2$ and $b=-i(\psi+e^{i\phi}R\psi)/2$ with the same independently cleared host in opposite orders. The difference between the two exit location probabilities is $\operatorname{Re}(e^{i\phi}f)$. A new signed exchange after a late phase $\theta$ measures $\cos\theta\,\operatorname{Im}(e^{i\phi}f)$. The full pair detector verifies both identities on the actual gateway output. At either exit quadrature the earlier measured middle clock-line frequency $p_1$ and local clock gap $g$ give the opposite bright fringe magnitudes $\cos(g)(1-p_1)+p_1$. Recording the exit position removes the term seen by the sign reader. At zero exit phase the sign reads $\operatorname{Im} f$. The old positive-quadrature receiving frequency is $(1-\operatorname{Im} f)/2$, which gives the observed factor of minus two between the phase contrasts. [Earlier clock-to-position identity](../gateway_exit_fringe/ClockExit.lean) · [Complementary sign and path reads](../rest_reference/README.md)

The next retained comparison exchanges the receiving and onward sites while the old departure site is a spectator. Summing the two new signs cancels the interference term. If the supplied coherent output has arrival probabilities $(d_A,d_B,0)$ on these three addresses, the resulting probabilities are $(d_A,d_B/2,d_B/2)$. The result also holds after copying the exit location and on every admitted input orbital. The separate direct three-register calculation checks the identical location rule. Thus the downstream difference is the part already present in the supplied exit's position counts. At a fixed recorded starting location the next contact adds no launch-phase dependence to the hop probability. [Finite occupation pullback](../charged_recoil/ChargedRecoil.lean)

This supplies a spatial-coherence premise on the actual released material on the declared exit. A reciprocal linear impulse still needs a common independently ranged axis, and the corresponding free kinetic energy must be read on that same released charge.

Replay from RER.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.gateway_exit_continuation.measure
~~~
