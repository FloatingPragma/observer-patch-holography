# Does the lighter resonance transfer one unit of charge?

Two simulated observers can use the public repair clock to exchange two prepared binary labels with **99.980% success on opposite inputs**, while equal inputs retain their labels. Both recover a local oscillation close to the calibrated W frequency. Reading both endpoints throughout the experiment reveals that the proposed charge can change in the pair as a whole. These records establish a clocked exchange of classical labels on the chosen preparations. The W⁺ and W⁻ assignments still require a charged interaction on the same measured resonance. [Two-station results](results.json) · [All joint counts](counts.json.gz) · [Weak-pole and matter-current calibration](../README.md)

## What the observers measured

At the endpoints of the registered seam (0,1) each station prepared the axial and one circular mode in the first material sector. Two orthogonal superpositions of those modes are the 0 and 1 standards for its oriented meter. The receiving observers read both endpoint labels, including an outcome outside the calibrated pair. A phase-sensitive detector on separate copies measured the local frequency. The experiment used all four input combinations, a fixed comparison at squared contrast 0.641708374023, fresh live SWAP comparisons, and an independently constructed two-port exchange. Each bank contained $2^{28}$ original simulated launches. [Frozen comparison protocol](PROTOCOL.md) · [Registered seam service](../../../../SPEC.md) · [Executable and reduction](__main__.py)

| At the seventh accepted tick | Opposite inputs observed to exchange | Total assigned charge changed on opposite inputs | Total assigned charge changed on equal inputs |
| --- | ---: | ---: | ---: |
| Fixed native booking | 99.747–99.749% | 0.251–0.253% | 99.9998–99.9999% |
| Live native bookings | 62.77–62.78% | 23.94–23.95% | 0 observed |
| Supplied conserving exchange | 99.873–99.875% | 0 observed | 0 observed |

The percentages span the two laboratories and both directions, rounded from their point estimates. Each predeclared zero count has a simultaneous one-sided upper bound of $5.85\times10^{-8}$ per launch. The protected sector meter, tested independently on both native arms, recorded zero transfers. With a deliberately installed exchange, that same meter resolved the transfer. The response of an oriented polarization and the stationary sector label give distinct candidate charge records. [Four-input intervals](results.json) · [Classification of conserved one-port meters](../../conserved_charge/README.md)

The fixed native frequencies were 0.438646 and 0.438648 radians per accepted tick. On orthogonal live stocks the two stations measured 0.440215 and 0.440227, with a seventh-tick visibility near 0.496. The previously measured W clock intervals on the supplied field chart ended below 0.438384. The counting intervals at the fixed settings distinguish these frequencies. The original material-rate calibration covered 0.43607–0.44049, so its wider uncertainty matters when comparing the source assignment. The two laboratories counted the same seventh accepted tick at their respective opportunities 22 and 12. [Independent frequency calibration](../README.md) · [Native clock comparison](results.json)

## Can a clock chosen by the observers improve the exchange?

An independent angular calibration selected **25 active repairs** before the endpoint readings were opened. Observers read at that count or at a deadline of 96 comparisons. Equal input stocks never produced a negative SWAP sign and reached the deadline unchanged. For opposite inputs the computed probability of missing the trigger was $4.85\times10^{-7}$. All timeouts entered the results. The independent use of the angular calibration gave an all-start lower prediction of 99.9793% or higher in each laboratory. [Frozen stopping rule](STOPPING_PROTOCOL.md) · [Booking times and joint outcomes](counts.json.gz)

The opposite inputs exchanged on **99.9803–99.9804%** of starts, and both 00 and 11 were always read correctly at the deadline. However, on 01 and 10 the total changed on **0.01957–0.01972%** of starts. Every simultaneous lower probability bound exceeded $2.4\times10^{-5}$. When the live booking instead used independently prepared orthogonal comparison stocks regardless of the delivered input, almost every equal input changed its total. This intervention identifies the source-dependent public booking as essential to the four-input exchange. These preparations are reproducible classical stocks; quantum transfer of an unknown input would need a complementary phase or untouched-reference test. [All stopped readings](results.json)

For either charge frame, at a fixed native firing count the source and receiver turn separately. Let $p$ be the probability of flipping either local label on opposite inputs in the full-turn frame. Then a complete exchange has probability $p^2$, and the two ways to change the total have probability $2p(1-p)$. Every partially rotating history with positive booking probability contributes a strictly positive failure. Live comparisons at each tick give the orthogonal stocks a mean phase factor $(1+\exp(i\gamma))/2$, where $\gamma$ is the full-turn angle. Its seventh power predicted both held complex fringes within their counting bounds. Stopping on a nearly half-turn suppresses the failures while retaining the same product action. [Finite probability and fringe identities](ChargeExchange.lean) · [Direct two-port tensor checks](test_charge_exchange.py)

The finite charged-current theorem gives opposite unit charge steps for the specified weak action on a matter doublet. The physical premise is an independently calibrated conserved electric charge coupled to this same massive resonance in the native model. A charge shared among correlated ports and a mediating field is outside the closed two-meter assignment tested here. The supplied weak field has independent current evidence for the provisional W⁺ and W⁻ roles. [Charged-current theorem](../../../../../../../Lean/Screen/ChargedCurrentDictionary.lean) · [Supplied matter absorption](../../../../../../experiments/mamenas_visser_family_measurements/particle_properties/bosons/README.md)

From the RER root, replay with

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.observer_metrology.weak.w_resonance --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q -W error model/candidate_laws/mamenas_visser/openwave/observer_metrology/weak/w_resonance
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/observer_metrology/weak/w_resonance/ChargeExchange.lean)
~~~
