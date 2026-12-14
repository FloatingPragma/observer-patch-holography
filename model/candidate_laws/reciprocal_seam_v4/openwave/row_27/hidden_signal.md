# When can a local pulse reveal a difference missing from every triple?

**Three visits are necessary and sufficient** on the [two stationary controls](../row_26/history_control.md) for one local intervention followed by one local measurement. At the third visit a phase choice at 291 changes how 481 and 483 share the response. Summing their readings hides the effect. Their clocks agree on the first arrival in both cases.

[Rates and exact contrasts](hidden_signal.json) · [Calculation](hidden_signal.py) · [Controls](test_hidden_signal.py)

## 2a · A phase choice at 291

Keep the [Level 4 release](../row_26/shared_relays.md) 291–290–481–483–480, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are prepared follow-ups on archived bridges. Use the minus and plus preparations on either side of the shared reference. At every undisturbed count all three consecutive triples give identical statistics across preparations. In particular the [two repeat prices](../row_26/live_source.md) and [timed contrasts](../row_26/live_prompt.md) cannot separate them. Their joint five-holder correlations differ. Even after a given local pulse the two preparations must agree on the mean price of the first visit. Each price term then uses only one pair and their pair marginals coincide.

Choose a common colour projector P of rank one. At release 291 multiplies this component by i or −i. This supplied local pulse leaves charge and flux unchanged. At a selected number of continuing records from the aligned release, 481 or 483 tests P. Use fresh copies for every stop. No intervening measurements. Let S be the match probability with i minus that with −i. Keep every outcome.

| Receiver | Elapsed | Minus preparation | Plus preparation | Exact change |
|---|---:|---:|---:|---:|
| 481 | 2 | −.09535744 | −.09535744 | 0 |
| 481 | 3 | −.02312968 | −.02350018 | −.00037050 |
| 483 | 3 | −.07222776 | −.07185726 | +.00037050 |
| 481 | 4 | +.00676410 | +.00684135 | +.00007725 |

Earlier S vanishes at each receiver by contact order. At count three 481 and 483 exchange with one another, preserving the sum of their two P readings. Their individually opposite changes are resolved even with .00005 absolute error per raw probability. A common rotation of the chart leaves this test unchanged. Record P versus its complement at the sender immediately after the phase pulse and forget the result. That operation removes all dependence on the phase sign, a control checked in a second basis.

## Why no single earlier local experiment suffices

Allow any trace-preserving operation on **one** colour at a chosen launch boundary, with one arbitrary local terminal measurement. Use either phase of the undisturbed sweep. The claim concerns the terminal marginal alone. A retained sender outcome compared jointly with the receiver or a shared ancillary system would be a different instrument.

Write D for the scaled preparation difference. To test a terminal effect P at holder j after n visits pull it back to Q = 4ⁿ U† Pⱼ U. For a launch at holder i block D and Q on that holder. The response coefficient of the map taking |a⟩⟨b| to |c⟩⟨d| is proportional to

    tr(Q_cd† D_ab).

For n=1,2 this is a multiple of δ_cd for every a,b. The calculation checks all 25 ordered holder pairs, both phases and both stops. Thus only the trace of each output block matters. Trace preservation gives exactly the unmodified answer, zero difference. Testing the first colour suffices since D and the visits commute with common rotations, and the intervention was arbitrary. Rank-one projectors span the local effects. Zero visits follows from the identical one-holder reductions.

At n=3,4 the two opposite pulses differ by 2i[P,ρ]. For G from the [integer construction](../row_26/history_control.py), the plus-minus preparation difference is 2G/(2520 · 40000000). Contract 4i[P,G] with Q and divide by 4ⁿ · 2520 · 40000000. The exact fractions are in the receipt. All contractions use Gaussian integers. Before the final division the bound 2 · 243² · 4 · 2520 · 27852 · 4⁴ is below 2⁵³, including both real products per component.

## 2b · Could this just be a changed flight time?

At 481 test the [random delay hypothesis](packet_clock.md) in either direction. One signed response must be a sum of nonnegative multiples of integer-delayed copies of the other. Permit arbitrary gain. The identical nonzero arrival at two fixes the coefficient at zero delay to one. From plus to minus the reading at three becomes **less negative**, impossible by adding copies of the negative arrival. From minus to plus the reading at four becomes **more positive** although all earlier contributions are negative. The test allows .00001 error per raw probability, including the two gain readings.

This rules out that scalar delay model on the supplied appointments. It leaves coherent filtering, different sampling phases and source-dependent material coupling open. Equality of the undisturbed regional prices does not certify equal pulse work, proper radius or gravitational stress. These are material phase responses without a calibrated optical path.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.hidden_signal"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_hidden_signal"
~~~
