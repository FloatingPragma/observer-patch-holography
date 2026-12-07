# A release observer can confirm that a neutral stock reached a second station

Observer A (1597173345) releases one sharply localized neutral stock into a six-port guide. Its opening has zero bond current. Observer B (1597173359), two guide links away by the short path, compares its own stock with the stock of the adjacent guard G (1597173357). When B sees the probe stock and G retains its opening stock, B can acknowledge a net transfer from the launched preparation. The calculation also gives a local directional reading on fresh freely evolving copies at the same landmark of B’s electric clock. [Release, archive digests, raw phase pairs and all outcomes](native-passage.json) · [Acquisition and replay](native_passage.py)

## How the observers avoid a false arrival

Use one vacancy in upper singles, or one upper single in vacancies. Couple the six ring links and the B–G link using the registered material terms. The other material links are parked. Each term exchanges two stocks or changes their phase, conserving the number of tags. Tags and media have equal electric charge. The charged reserve for the acknowledgment stays off the active guide during flight. Both mounted Level 202 cuts agree on the enrolled edges, face orientations and electric preparation. These are commissioned release trials; each quoted probability is calculated from the native generator.

With no launch there is at most one tag, at G. If B reads a tag while G reads its opening stock, the two reports require one more tag than the blank contains. With one launched tag, an accepted comparison places exactly one excess tag on the ring, at B. This holds at every observation time, including after earlier unsuccessful inspections. It identifies the net stock transfer in a system of indistinguishable excitations. [Checked count implication](GuardedPassage.lean)

A reader accepting B alone has a real false signal. In the vacancy-guard blank the accepted stock can move directly from G to B. Its leading small-exposure probability is $t^2/4$. With a launch at A, the guarded event first has amplitude $-t^2/8$ and probability $t^4/64$. The mounted generator gives the guarded matrix elements $H_{BA}=0$ and $(H^2)_{BA}=1/4$ on each of the four source/probe preparations. For the complementary probe the same statements hold with the two stock names exchanged.

## Date a local detection and send its acknowledgment

Two neighboring faces support the already calibrated electric hand. Each station reads successive local oriented tap differences against the matched blank. The decoded landmarks start with $(1,1)$, $(1,4/9)$ and $(4/9,-29/81)$. The first pair marks release. Between field updates the apparatus applies one half unit of material exposure. This relative booking is supplied. The phase decoder takes only the local pair as input. The independently read A and B hands have the same landmark spacings on this preparation. [Original local hand calibration](../../instrumented_survey/autonomous.py) · [Physical face orientations and station taps](../../source_force/ring_light.py)

At a nominated landmark both B and G read their stocks sharply. Every unsuccessful outcome evolves as a separate branch. The table includes all branches and sums the probability of a **first** accepted record through B’s sixth landmark.

| Vacancy guard, probe preparation | Inspect every landmark | Inspect every second landmark |
| --- | ---: | ---: |
| No launch, accept B alone | 1.671335% | — |
| No launch, require B and G | 0 exactly | 0 exactly |
| Launch at A, require B and G | 0.985475% | 0.414205% |
| Upper-single guard instead, same launched vacancy, require B and G | 1.091564% | 0.544857% |

The observation schedule changes the measured first-arrival distribution because the sharp stock readings affect subsequent propagation. The native electric evolution with fixed faces gets zero signed current from every neutral guide exchange. An unassisted electric pulse therefore cannot reflect the position of this tag in this apparatus.

After an acceptance, a commissioned transponder can write a reverse winding on B’s face. Its usual spare port lies on the live guide. To preserve the preparation, the observer parks a charged reserve at 1597173354 and borrows it only for the winding. A sequence of native swaps through G and B restores both intermediate stocks, and its inverse returns the reserve after the mark. The gate and the return stroke restore all material labels. This pulse changes A’s signed reading from 0 to $+1/3$ at its next phase landmark. An acknowledgment delayed by one of B’s landmarks first reaches A one landmark later. The phase readout uses matched clock/blank replicas. The transponder freezes field updates during its commissioned operations. A passive moving-target reflection, instantaneous speed from a Doppler shift, and proper light-time for the return require other evidence.

## Read the local direction before capture

On fresh copies let the tag evolve freely up to a nominated B landmark. Then park the guide and use two opposite native quarter-turn analyzers on the incoming ring link 1597173356–B. G must still report its opening stock. Reading B after each analyzer gives probabilities $p_+,p_-$ with failures retained in the denominator. The local probability current into B through that link and in that guard sector is $(p_+-p_-)/2$ in material-exposure units. The measured swap matrix element is $-1/2$. If $u,v$ are the two single-tag amplitudes at B and its neighbour, the native quadratures give $(|u|^2+|v|^2)/2\mp\operatorname{Im}(u^*v)$. Current into B from that bond is $-\operatorname{Im}(u^*v)$. [Analyzer and count identities](GuardedPassage.lean)

At B’s first landmark with the vacancy guard, the two analyzer readings are 0.030272907131 and 0.028062854541. The inward current is **0.001105026295 per material-exposure unit**. Two controls with identical local stock probabilities of 1/2 but opposite phases give currents $+1/2$ and $-1/2$. This supplies a local direction test that an arrival count alone cannot perform. Turning this probability current into a probe speed relative to local light still needs an independently qualified propagating packet, physical range calibration and a common clock-and-light comparison. No source-dependent lapse is resolved by these two phase hands.

Run from the RER root. The default uses the deposited local field pointers. Passing the mounted observations directory also checks both run manifests, all enrolled edges and the two orientations of each measured electric pointer.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity.release.native_passage
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_26/mass_gravity/release/GuardedPassage.lean)
~~~
