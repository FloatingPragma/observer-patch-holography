# What can one receiver time without the remote answer?

**2a · Local observation.** From marker 2 on the seven-holder 1235 guide, an unread question at 5 changes the probability of seeing the visitor back home at the fourth return by +.05452536. Asking one return later removes the effect. On every ordered pair the first change occurs at the sum of the two measured first arrivals. This is an independent home reading.

**2b · Common interpretation.** Even allowing for rounding to the next return and arbitrary clock offsets, an interpretation by one speed on the material ruler needs **more than .28334 returns of extra turnaround** at 5. With the finite angular calibration the lower bound is .28349605 and .28349686 suffices throughout. The detector takes zero extra registered services. The experiment leaves physical delays within a return unresolved. These are visitor response measurements. Optical travel requires its own calibration.

[Endpoint records](dial_return.json) · [Calculation](dial_return.py) · [Independent test](test_dial_return.py) · [Algebra](DialReturn.lean)

## Which events are timed?

Use release 20261203-electric-seams-v1, campaign 20261213-v4-r13952-01, radius 13952, seed 2026120202, entry 1235. The archived guide has manifest SHA-256
\(\mathtt{da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07}\).
These are calculated follow-ups. Each seven-entry array is in the [registered order](axis_words.json). Holders 2 and 5 are 1370901768 and 1370899718.

Use the [matched clock preparation](cell_clock.md) with a colour visitor at 7 and the equal coherent sum of the twenty neutral words. Condition on its arrival at \(i\) at reference return 19. The two independent receiver histories time one return in [.67822,.68220] modular units with that choice of reference. Fresh copies preserve the moving experiment. The matched appointments are given by those two clocks. A separate local modular calibration at each interior holder is not assumed.

* **One leg.** Read presence at \(j\) at returns 20, 21, 22 and 23 on separate copies. The earliest positive probability is the directed first lag. The complete joint law at lag four reproduces the earlier [calibration](cell_probe.json).
* **Echo.** At \(j\) perform a presence measurement at an intermediate mark or omit it. Keep the hit and the coherent miss, discarding the answer. At \(i\) compare terminal presence at the same final mark. No time for carrying the answer enters the delay. The receiver knows the trial setting. For each total lag \(n\) test every interior lag \(m\). A maximum absolute change over \(10^{-5}\) registers a response. The settings at lags up to four use marks 19 through 23. For lags five and six use further matched starts named in the receipt. All seven starts are possible at each chosen mark.
* **Conditional restart.** Each legal exchange maps the twenty neutral arrangements at one position bijectively to the twenty at the next. The electric cost is constant on each position. On this preparation a hit leaves the same uniform combination at that position, independently of the conditioning mark. With one-return matrix \(U\), the quiet amplitude and the amplitude via the monitored hit are \(A=(U^n)_{ii}\) and \(B=(U^{n-m})_{ij}(U^m)_{ji}\). The change is \(|B|^2+|A-B|^2-|A|^2\). A nonzero outward and return amplitude is necessary. Their interference could still give a zero change.
* **Independent check.** The reader propagates all 140 alternatives and keeps joint rates rounded in units \(10^{-12}\). A separate 140-bit calculation exponentiates seven-dimensional generators and verifies each input within \(3\cdot10^{-12}\). The minimum conditioning probability exceeds .00850. Propagating the numerator and denominator errors allows \(1.2\cdot10^{-9}\) per change. The smallest first directed hit exceeds .01562. The smallest leading echo magnitude exceeds .0000403. Earlier changes round to zero. The tree gives the exact support check. On the unique simple route from \(i\) to \(j\), an arrival must wait for the first available exchange on each successive contact. A relative decline in visit order costs an additional period. A reverse excursion cannot advance that first encounter. The observed first hits attain the resulting lower bounds. For \(n\) below the sum of the two directed bounds, at least one factor of \(B\) vanishes for every intermediate question. The calculation uses probabilities with no sampling noise.

### How immediate is the intervention?

In the comparison \(2\to5\to2\), the quiet answer at 23 is .33045618. A question at 21 adds .05452536. A question at 22 leaves the quiet answer. No evolution is inserted between the measurement and the continuation. At finer resolution the effect occurs just after services 4, 5 and 6 of the twelve since the initial projection. Service 6 omits site 5 and commutes with both of its answer projectors. A measurement immediately before or after that service has identical consequences for every later reading. The result excludes a compulsory extra full return. The clock calibration does not divide one return into three independently timed subintervals.

## What endpoint corrections can account for the timings?

The four exact echo readings already test the order in a distance law. From 3, questions at 4 and 7 both first matter after two returns. Their two calibrated lengths are equal. In a strictly increasing delay law plus additive origin and remote terms this tie forces equal remote terms. From 1 the same two questions first matter after four returns despite lengths 2.60554 and 1.97337. Separate monotone calibrations of the two origin clocks preserve their exact ties. This argument uses the finite direction calibration and exact timing. Allow for unresolved delays as follows.

Let \(d_{ij}\) denote the independent [material survey](cell_hull.json). A first reading at \(k\) places its delay in \((k-1,k]\). Write \(t_{ij}=s d_{ij}+a_i+b_j\) with \(s>0\). A clock offset can contribute with opposite signs to \(a_i,b_i\). Require only \(a_i+b_i\ge0\). The echo at 2 after asking 5 is assumed to take \(t_{25}+t_{52}+w\). Here \(w\) includes any extra time at reversal, including waiting for the comparison gate.

The directed lags on 12, 24, 37, 45, 53 and 65 equal one. Lag 17 is three, 64 is two and the echo via 5 is four. Set
\[
 x=d_{12}+d_{24}+d_{37}+d_{45}+d_{53}-d_{17}-2d_{25},
 \qquad k=d_{64}+d_{45}-d_{65}.
\]
Add the first five fast legs and subtract leg 17 and the echo. The result is below zero and equals \(sx+(a_3+b_3)+(a_4+b_4)-w\). Replace 45 by 65 and also subtract leg 64. This result is below −1 and equals \(s(x-k)+(a_3+b_3)-w\). Hence \(w>\max(sx,1+s(x-k))\ge x/k\) since \(0<x<k\).

The two [scalar count panels](cell_probe.json) give separate lower bounds .2833479 and .2833593 on their simultaneous 99.9% calibration event. The finite angular calibration gives .28349605779. The receipt checks three alternative fits to all 84 bins. A common wait of .283496857793 works. A wait of .5506 gives more than .022 returns of margin from either edge. Zero wait also fits if negative net latency is allowed. These time fits do not predict the transfer probabilities.

**A decisive measurement.** Bound the physical turnaround at 5 below .28334 of the matched return and establish a single delay calibration on these channels. Then the common-speed additive model fails even with clock offsets and one-bin ambiguity. The commuting service illustrates why identifying a zero-duration physical intervention from these records alone is unsafe. Even one third of a return, if granted, would suffice for the sharper fit.

**Additional receipt check.** For zero wait on all echoes, enlarge the early allowance to \(B\) in \((k-B,k]\). The first fast sum gives \(2B>2+sx\). Subtract the two echoes via 15 and 26 from the six fast legs 12, 24, 31, 46, 53 and 65. The same cancellation gives \(2B>4-sy\), where \(y=2d_{15}+2d_{26}-d_{12}-d_{24}-d_{31}-d_{46}-d_{53}-d_{65}\). Thus \(B>(2x+y)/(x+y)=1.13923287\) to the shown precision. The wider-bin control fits within 1.1392329.

## Replay from RER

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.dial_return"
.venv/bin/python -B -W error -m pytest --import-mode=importlib -q -p no:cacheprovider "$k/test_dial_return.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/DialReturn.lean")
~~~
