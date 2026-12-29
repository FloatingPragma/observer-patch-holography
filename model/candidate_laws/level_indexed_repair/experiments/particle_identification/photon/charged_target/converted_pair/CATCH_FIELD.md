# Which face readings distinguish the arrival at X?

On the prepared Level 202 guide, X = 32676889 receives one payment at the end of the optical flight from 1940. Its [independently calibrated signed reading](CATCH.md) changes by −3. A further grant lets X pay a neighbour. Can observations around X identify the arrival and measure the strength of the optical field that produced it?

### One grant, three independent face settings (2a, 2b)

Thirteen observers price their next doors on matched copies. The six doors around each of the three oriented hexagons at X give one signed circulation. Write the three readings in the order of the neighbour each hexagon visits first, L = 32676876, D = 32676894, R = 32676866. These coordinates label measured circuits. Their directions in an observer’s reconstructed space remain uncalibrated.

Keep X ready to pay R. Change only opening doors away from the enrolled flight to shift each face reading independently by one in either direction about **(−2, 3, 3)**. Choose the centre by attainability and the number of quiet doors required. Reproduce each setting on the B substitute for the 1940 launch. One quiet door at 32676874 on the substitute is preset to the orientation the long flight leaves there. For a given launch and turn the seven settings retain the entire incoming ticket sequence. The local clocks count each home’s received and issued payments. Each receiver also independently prices its next payable task.

| Preparation at the same challenge dose | Extra tasks affordable at L, D, R after X acts |
| --- | --- |
| Either illuminated source, X facing R, centre or any of six unit changes | (0, 0, 1) |
| Either illuminated source, same centre, X facing L | (1, 0, 0) |
| Flight diverted from X to N, or source dark, centre, X facing R | (0, 0, 0) |

Both original turns and both physical collars agree. Every illuminated X→R payment increments R’s own receipt count by one. The centre alone admits three different outcomes. At the fixed door the captured work is detectable against diversion and dark, with exactly zero change along all three tested face coordinates. [Native acquisition](catch_field.py) · [Paid records](catch_field.json.gz) · [Independent reader](catch_field_read.py)

### Recognizing a paid arrival

In a second preparation X starts vacant, ready to pay R. All three neighbours face X. Admit one grant at just one of L, D, R or X. In the first three cases the funded neighbour pays X. Before and after this admission, price the same thirteen doors. Their common opening face reading is (−2, 0, 3).

| Where the grant enters | Change in the three face readings during admission | Newly affordable work at R after the common X challenge |
| --- | --- | ---: |
| L | (+1, −1, 0) | 1 |
| D | (0, +1, −1) | 1 |
| R | (−1, 0, +1) | 1 |
| X directly | (0, 0, 0) | 1 |

Any two of these face differences distinguish all four enrolled preparations. This local comparison is independently checked by both ends of the incoming contact. X’s receipt count increases by one for each arrival and stays fixed on direct funding. All four produce the same X→R ticket on challenge. R’s own earlier payment changes which task it can afford next on the R-funded preparation. [Controls for indistinguishable launch histories](ORIGIN.md)

### Predict the landing with its tickets withheld

Train a lookup on the four local admissions above. On each optical preparation, independently price the thirteen doors immediately before and immediately after the last payment, or across the dark interval. Supply only the change in face readings to the lookup, then unseal the bilateral tickets. It identified **all 32 D→X arrivals**, including four with X turned towards L for its later payout. Both D→N diversions gave (0, 0, +1), outside the four local standards. Both dark comparisons gave zero, indistinguishable on the faces from direct funding. The L and R face pair preserves all three of these verdicts. Even at the common ending value (−2, 3, 3), the catch and diversion have different preceding readings, (−2, 2, 4) and (−2, 3, 2) respectively. The full ending survey alone discards the difference.

The single-payment inference extends beyond the four standards. A payment changes the signed circulation exactly on each surveyed boundary it traverses, with the sign fixing its orientation. The D and R rings share only the D–X edge. A rise of one on the D ring and a fall of one on the R ring on a one-payment cut therefore identifies **D paying X**. One can check all three possible ready doors at each of the thirteen workers. Six signatures with two nonzero entries each have exactly one preimage, one for each directed X spoke. The diverted signature has four possible single-contact preimages. Nine local settings and every external payer give zero. Only the D and R face pair singles out D→X among all single payments. The L and R face pair suffices for the different task of reproducing the four-standard lookup on the enrolled optical trials. This inference uses the enrollment’s one-payment interval. In the [two-payment control](SPLIT.md), X pays R and then L. Their changes sum to precisely the same three numbers even though D never paid X during the two payments. The closing comparison answers who paid whom only at the stated temporal resolution.

### Which response does the experiment exclude?

Test whether the actual scalar work increase at R is an intensity of these three surveyed readings. Allow an arbitrary coherent reference, any number of real or complex amplitude channels, and an affine background. Write the prediction as $W(F)=k+\ell(F)+\|b+AF\|^2$ with common coefficients within the compared settings, linear $A,\ell$, and nonnegative intensity weights absorbed into the norm. The symmetric second difference on a unit step $e_j$ is exactly $2\|Ae_j\|^2$. The three measured second differences vanish, so **the only such amplitude map to this work reading is zero**. This holds for each lit launch and turn separately. With each of the three work values within $\epsilon$ of the same value, $\|Ae_j\|^2\le 2\epsilon$. [Lean proof](CatchField.lean)

The same question can use an incoming *change* $g$ instead of the absolute readings $F$. The three physical incoming changes in the second table span a plane and sum to zero. Hence $\sum_{i=L,D,R} W(g_i)-3W(0)=\sum_i\|A g_i\|^2$. The observed left side is zero. This excludes sensitivity of that form to **either direction in the measured plane** on the four local preparations. The normal component is unconstrained.

These conclusions concern newly payable work at R under one common challenge. A thresholded counter, a different field observable, or a detector of a relative phase could return different readings. The [upstream two-face experiment](../../field_release/README.md) independently tests propagation. To connect the tracked release to an electromagnetic quantum and the catch to a charged lepton, the [joint current test](../../../joint/weak_weights/LEPTON.md) requires the same beam on independently identified weak channels. The [three-region electric comparison](SPLIT.md) specifies which observations at the catch could distinguish a single charge from separated thirds.
