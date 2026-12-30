# The same incoming signal leaves on a different bearing

Observers 16 and 18 each received a freely released signal through the same contact on two preparations. Both preparations spent six units and had the same first moment on the source chain 5, 12, 25. Moving from (3,3,0) to (4,1,1) changed the outgoing contact at both receivers. Four observers priced all six ranges among themselves at that arrival. At the six-unit bid **all six ranges agreed across the two preparations** at each detector. The complete signal paths avoided the three source homes. [Registered ruler forecast](https://github.com/FloatingPragma/observer-patch-holography/commit/add63778b6) · [Signed records](books.json.gz)

**Can 18 read a bearing from its own apparatus?** At the arrival cut the laboratory paid three units at beacon 5 on a separate copy. On both source preparations 18 recorded its entire unilluminated journal, followed by exactly one extra receipt from 7 and a payment to 9. This extra receipt was its third new credit after the cut on the first source and its first on the second. Separate paid jobs at 18 show its three-contact cycle going 9 → 7 → 35 → 9. The free signal left on contact 9, one place before the measured beacon, or contact 35, one place after it. Thus 18 measures a signed change of side relative to a named beacon using its own contact and clock records. Equal physical angles between consecutive contacts require an independent calibration. The same beacon at 16 produced equal extra counts through 7 and 29 at all three bids and supplied no unique direction by this reading. [Beacon and detector records](beacon.py)

Looking at incoming signals gives an astronomical version of the experiment. On separate copies, the fixed emitters 7 and 52 first appeared at 18 through two distinct contacts on one source preparation and through the same contact on the other. A subsequent experiment delivered signals from 7 and 20 on a single continuing bank. The reference from 20 arrived through 9 on 18’s credit 58 in both cases, while the other emitter switched sides. [Two emitters in one observer’s sky](two_stars/README.md)

| Observer and incoming signal | Outgoing contact, first → second source | Course change, first → second | Angle between outgoing chord and beacon 5, first → second |
|---|---|---|---|
| 16 receives from 7 | 7 → 29 | 180° → 110.37° | 62.38° → 61.04° |
| 18 receives from 35 | 9 → 35 | 104.53° → 180° | 79.13° → 73.19° |

Angles are **Euclidean comparison angles**. Three measured distances fix each triangle and its angle by the cosine rule. The course change compares the direction of arrival with the outgoing chord. On a return the signal goes straight back to the home that paid it. The last column uses the direction to observer 5 as a reference. Reflection and overall orientation remain free.

The first transfer from launcher 7 and the sixteenth from launcher 52 identify the incoming receipts. The blank continuation reproduced the complete original flight. Subtracting its issues from each bid continuation measured the additional work. All 72 purchases (108 pair readings over three bid sizes) reproduced the forecast under both service orders. A routed replacement changed the admission books but preserved every measured range and outgoing contact. The [archive reader](read.py) includes the three- and twelve-unit bids.

**Would observer 16 infer bending toward the source?** A flat tetrahedron gives the first row above. A hyperbolic tetrahedron with curvature −16 per squared work unit fits the same six distances exactly. Its angle to beacon 5 goes from **19.5722° to 19.6614°**. Thus even the sign of the change relative to the beacon depends on the geometry fitting those four homes. The [rational certificate](charts.py) checks positive definiteness of the flat Gram matrix, signature (+,−,−,−) of the hyperbolic cosine-distance matrix and the angle orderings.

These records establish a change of direction on an independently priced reference. Crediting gravitational light bending requires an independent identification of the signal as light and a physical angular calibration predicting a held bearing around the same measured mass.

Run `python3 -IBS forecast.py`, `python3 -IBS read.py` and `python3 -IBS charts.py`. The model environment can reacquire both service orders with `python -IB acquire.py`.

The three bid sizes give a sharp finite limit on their common calibration. [Ruler agreement on both branches](RULER.md)
