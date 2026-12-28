# An angular reading on the same counted emission

Observer 160 can distinguish three spatial axes of a one-unit emission from source 1940. It uses three settings of an unmarked, six-position aperture. Every setting passes one opposite pair of entrances. On the matched setting the source payment arrives in every trial; on either rotated setting it never arrives. The outcome is unchanged when the signal travels around the selector in the opposite sense. These three preparations have equal released counts and zero first angular moment. The detector resolves their second angular moments. Their response also gives a basis-independent test of a polarization-only interpretation. [Registered comparison](PLAN.md) · [Local books](books.json.gz) · [Results](readings.json)

## The receiver's reading

The same physical source always pays 2035 through its side zero. A preselected exit along a six-triangle ring leads to one of six physical shutters. Each exposure releases one spendable unit. An empty shutter absorbs it. A shutter with one resident can pay it onward to a common receiver through the same last payer, 417. Receiver 160 starts empty. After the signal settles, a separately funded clock payer, 167, pays 160 once. The flight requires no other grant. Every page is unmarked.

On 160's own record **`04 03`** means that it received the signal from 417 and then the closing payment from 167. **`03`** means that it received the closing payment at its first credit. A closed shutter has its own positive receipt of the unit. Each opening and direction was tested separately for all six exits. We also took six no-emission controls. The reversal changes physical routes, while the all-open and all-closed controls return the two different receiver books for every exit. An aperture that opens alternate shutters passes exactly one of each opposite pair. Neither the protocol cut used to introduce the clock payment nor the count of 3–30 signal transfers supplies a proper duration. [Independent ticket matcher](read.py)

| Two open shutters | Launch 0 or 3 | Launch 1 or 4 | Launch 2 or 5 |
| --- | ---: | ---: | ---: |
| 0 and 3 | 1 | 0 | 0 |
| 1 and 4 | 0 | 1 | 0 |
| 2 and 5 | 0 | 0 | 1 |

The entries are the fractions of closing payments received at credit two. Each column equally enrolls its two entrances. The table was recovered separately for each circulation. Its three settings use the same stock budget. Addresses of the six shutters in cyclic order are 1943, 1992, 2011, 2030, 2019 and 1930. The apparatus changes which two shutters have an available resident. Thus the setting acts on the freely propagating unit before its common final link. Once the link is reached, even the entire unmarked local book at 160 has lost the entrance distinction.

For a six-position azimuth convention let entrance \(j\) have angle \(\pi j/3\). Opposite positions cancel in the first angular moment. Their second angular phases \(e^{2i\pi j/3}\) agree. If \(T_a\) is the measured fraction through aperture \(a\), the second moment is \(T_0+e^{2\pi i/3}T_1+e^{4\pi i/3}T_2\). The three preparations therefore give the three distinct cube roots of unity. First-moment cancellation uses the equally enrolled opposite positions, independently verified from the shutter books. The six cyclic neighbors are physical. Equal angular spacing is a calibration convention here, and no survey in reconstructed 3+1 spacetime has established a transverse plane for the flight.

## Can a polarization qubit alone predict these books?

For aperture \(i\) and launch axis \(j\) write \(p_{ij}\) for the pass probability. The comparison

\[
W=\sum_{i=0}^2\left(p_{ii}-\tfrac12\sum_{j\ne i}p_{ij}\right)
\]

gives **3** on both measured tables. Every model that communicates only a single qubit to a fixed binary effect for each aperture satisfies **\(W\le9/4\)**. This bound permits arbitrary mixed preparations, unsharp effects and shared randomness independent of the preparation and aperture choices.

To see the bound, write the preparation as \((I+r_j\cdot\sigma)/2\) and the pass effect as \((a_i I+e_i\cdot\sigma)/2\). Positivity and normalization give \(|r_j|,|e_i|\le1\). The constants \(a_i\) cancel. For \(\bar r=(r_0+r_1+r_2)/3\), the result is \(W=(3/4)\sum_i e_i\cdot(r_i-\bar r)\). By Cauchy–Schwarz its maximum is at most \((3/4)\sqrt{3\sum_i |r_i-\bar r|^2}\le9/4\). Independent averaging preserves the inequality. Three unit Bloch vectors spaced 120° apart with matching effects attain equality. They give pass probabilities 1 on the diagonal and 1/4 off it, as do ideal linear polarizations measured at relative physical angles 0° and 60°. If every entry of the observed identity table were perturbed by less than 1/8, it would still violate the qubit bound. The exact identity table requires at least three orthogonal supports in any such quantum encoding, since taking an effect with certainty and rejecting it with certainty place the two supports in its orthogonal eigenvalue-one and eigenvalue-zero spaces.

The apparatus gives the reason it can exceed the bound. The payment reaches one of six distinguishable physical entrances before any common link. A classical three-valued entrance-pair label accounts for the entire three-by-three table. The alternating-aperture control additionally resolves the two members of each pair in sharp exposures. Spatial modes of an ordinary photon could also carry such information. These books establish an angular mode of the propagating paid signal. Carried helicity, an internal polarization degree independent of arrival position, and coherent phase between entrances remain open.

## Domain and replay

A held comparison sends the common final payment to fresh detectors, back into a previously visited relay, or into a race with an independent pilot. It distinguishes information read from the route and its duration from information delivered on the common payment alone. [Downstream records and two clocks](erasure/README.md)

The configuration uses the physical Level 202 adjacency and collector rule. On the rest of the complete sphere every working register has one parked unit and there are no further grants. Outside the prepared corridors nobody can make a first payment. Starting with one spendable unit gives a single next paid link by induction until a vacancy absorbs the unit. The fixed closing payment follows after that clearance. All paid links in this protocol occur inside both tested collars. The native collector veto is clear throughout the routes. Both collars gave identical books on 78 exposures, including the controls. This proves the finite comparison for the specified whole-domain preparation. The arbitrary location of the source, shutter settings and external completion probe are supplied apparatus. [Native acquisition](acquire.py)

From this directory, run `python3 -B acquire.py` for both native replays and `python3 -I -S -B read.py` for the simulator-independent reading.
