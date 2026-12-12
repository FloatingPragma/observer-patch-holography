# Can a faster arrival identify the lighter product?

The same receiver can register the neutral product **53.53 times as often** as its charged partner even when both move with the same exchange strength. A large electric bias produces this difference on the test track. Three comparisons distinguish the bias from a genuine change in the rate of exchange. They predict the readings at a second receiver. [Exact probabilities](readings.json) · [Design and choices](DESIGN.md)

## A shared source and the same two receivers

At Level 202, owner 1569405423 held a double and 1569405422 held a vacancy. At their eighth service rank the double split. On the archived sharp shot the first owner kept the neutral upper and its partner took the negative lower. At rank 30 the first owner met a vacancy at 1569405421. The contact was quiet. The vacancy stayed empty. Neither rank measures elapsed time. [Original records](../SHARD_RECEIVER.md)

On fresh balanced copies, keep all four signed terms of that conversion. Each has probability 1/4, including its private coin. The partner's charge identifies which product starts at the first owner, each with probability 1/2. The travelling stock has load one in both arms. On sharp calibration copies the receiving owner checks its occupancy and outward charge sum. Its peer checks the opposite transfer. With the conversion withheld a full exchange delivers the double, of load two. With ordinary repair after the conversion neither product moves. The flight test opens an extra coherent exchange contact from the source to 1569405421, then tests a second contact to 1569405413 on separate copies. No further material launch is made during a wait.

The [Collider reader](source.mjs) supplies signed sharp columns on the release wiring. A complete Level 1 control uses the strict pair 1 and 3 and receivers 18 and 28. On each replica all other rim stations are vacant. Three colour references, each worth one positive charge third, balance the source via the partner. Initial outward fluxes on that path from the source are −3, −3, −2, −1 in thirds. Each oriented rim link starts at the same flux F. The receipt lists both port numbers, slots, ranks and the archived electric changes. All eight calibration branches pass the closed charge comparison. The complete histories of the external references and track are supplied preparations.

## What distinguishes a slow crossing from a large electric cost?

For the first comparison, call the two distinguishable records home and away. The charged alternative writes three extra thirds on crossing. A return undoes the write. The neutral leaves the link unchanged. With the electric phase of [c4](../../../SPEC.md#declared-construction), one field action per exchange action, the charged work difference between the two addresses is

$$d=((F+3)^2-F^2)/36.$$

For the neutral it is zero. Both addresses have the same two rim contacts of unequal load. They contribute the same constant at gain eight. The odd exchange projector on the active contact contributes half its gain J to each diagonal and −J/2 between home and away. Removing a common energy gives the matrix

$$H=\begin{pmatrix}0&-J/2\\-J/2&d\end{pmatrix}.$$

Each receiver uses a supplied exponential timer of mean one exchange action. On separate copies the observers measure arrival probability p and the two signed means x and y of the dressed exchange interference. The positive ports project onto the normalized sum of home and away, or home plus i times away. The electric write belongs to the away alternative. A sharp intermediate record would erase that comparison. The two signs exhaust the outcomes for each setting.

For the instantaneous means the equations are $x'=dy$, $y'=J(1-2p)-dx$, $2p'=Jy$. Initially all three vanish. Integrating each derivative against the timer density $e^{-t}$ returns its mean by parts. For the timer averages this yields $x=dy$, $y=J(1-2p)-dx$, $2p=Jy$. A nonzero transfer rate forces nonzero y. The observer therefore infers **J = 2p/y and d = x/y**. A common change of timer scale multiplies both inferred gains by the same number and cancels from their ratio. [Lean proof of the inversion and scale cancellation](SiblingFlight.lean)

| Initial F, thirds | Neutral arrival | Charged arrival | Charged bias inferred | Neutral / charged inverse gain |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1/4 | 8/33 | 1/4 | 1 |
| −3 | 1/4 | 8/33 | −1/4 | 1 |
| +3 | 1/4 | 8/41 | 3/4 | 1 |
| −60 | 1/4 | 8/1553 | −39/4 | 1 |
| +60 | 1/4 | 8/1713 | 41/4 | 1 |

These are conditional probabilities of the ideal commissioned apparatus. At zero rim flux the charged positive ports have probabilities 37/66 and 49/66. At −3 the real port changes to 29/66 even though the arrival probability is identical. Changing the charged exchange to 1/16 gives an inverse gain ratio of 1/16 across all five backgrounds. This positive control detects a real rate difference. The common unit gain in the main test is a declared setting.

## Checking the next receiver

On a fresh copy open both consecutive exchanges. The middle address participates in two active contacts, giving it an additional diagonal J/2. The three relative energies are 0, d + J/2 and 2d, with −J/2 between neighbours. At zero circulation the inferred rates and biases predict last-address probabilities **19/260 neutral and 632/9797 charged**. Doubling the timer mean gives 1/5 and 172/1093. Applying the actual dressed exchange columns to all three possible joint words reproduces the complete distributions. A faulty second contact with half gain changes every tested distribution. These are checks of the model reduction on fresh settings. The flight probabilities have no independent experimental acquisition.

The [calculation](measure.py) integrates the density exactly by solving $(I+iT[H,\cdot])\bar\rho=\rho_0$ for each mean wait T. An [independent implementation](test_flight.py) uses closed two-site formulas and spectral integration of the three-site matrices. It agrees within $10^{-13}$ on the held probabilities. The exact fractions assume ideal signed ports, common timer calibration and parked faces. They have no sampling error.

The release comparison separates occupancy, electric work and hopping on the same product. The [energy ambiguity](../COMPENSATED_REFERENCE.md) survives. Adding opposite constants to the two weak labels changes neither their summed energy nor any of these probabilities. Neutral shares of 1/1000, 1/2 and 9/10 give identical records. The neutral has no kinetic advantage after bias correction in this apparatus. A physical lightness bound needs an independent energy difference or a calibrated recoil of the same released product. The primary conversion supplies no self-propelled onward hop. OW-09 is Partial locally and on HOLD.

## Replay

Use the RER virtual environment and the [sibling Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/c8c80afcab1a87d49903cde87551c23c98fd5aa2). The electric release is `20261203-electric-seams-v1`. The [Level 202 manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r3000/manifest.json) has SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [Level 1 register](../../../runs/manifest.json) has SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The mounted camera check reads seven hashed arrays. The bounded replay checks the deposited camera and the Level 1 archive.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_09
.venv/bin/python -B -m "$pkg.sibling_flight.measure" --verify
.venv/bin/python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_09/sibling_flight
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_09/sibling_flight/SiblingFlight.lean)
.venv/bin/python -B -m "$pkg.verify_shard_weight" "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r3000/material"
~~~
