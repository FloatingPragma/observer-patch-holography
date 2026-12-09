# An exterior observer reads where a released stock goes

Can a weighed change inside the chamber change where an exterior marker is found? Yes, on the enrolled 249–254 contact. Observers 249 and 254 compare the loads at their own ends. With the same initial colour stock at 249, increasing the five-contact source energy by 0.0144047586 contact units changes the predicted probability of finding the stock at 254 by **+0.00109626162** in the long exposure below. The native electric currents and exchange Hamiltonian give this number without fitting any motion. A launch in the opposite direction gives exactly the same change in crossing probability. A neutral marker on the same contact has zero source contrast at every exposure. [Predicted load comparisons](result.json)

## Who prepares and who reads

The six chamber owners use the two previously weighed stationary source directions on the Level 202 radius-7,904 run of release `20261203-electric-seams-v1`. The manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. A sharp stock read preserves the matched energy contrasts of this family. Park the source material after that read. Use the same four enrolled electric faces in both arms and their archived initial fluxes. Send no pilot, and keep the intermediate 203–200 material contact parked throughout. After the chosen face advance park the faces. A face advance identifies an appointment in the apparatus. [Source preparation and retained energies](../tagged_mass_response/released_source/CENTRAL_VARIANCE.md) · [Enrolled receiver faces](../../gravity_submissions/receiver_ports/README.md)

At 249 the archived load is one and charge is +1 in thirds of the electric unit. The colour completion uses label 1. At 254 there is a vacancy. Leave only their enrolled material exchange open during the dwell. The two owners compare which end has load one. For a reversed launch, first make a full dressed exchange on the same seam with the field faces parked. It reverses the location of the stock and makes the corresponding unit change in signed flux. For the neutral control, instead transfer the enrolled neutral weak single from 251 to 249 by a full exchange after parking the faces. This changes the donor seam alone, leaving the signed 249→254 flux intact. Now the two possible load orientations have equal charge at both ends. All controls use fresh copies.

The neutral crossing fraction calibrates the pulse on the same receiver contact. If its local exposure is $t$ in contact-action units, the reference changes end with probability $u=\sin^2(t/2)$ for every incident flux. Use the increasing branch from zero to the first maximum. A reference fraction of one half specifies a quarter turn. The comparison assumes reproducible local bookings between stock and reference copies. The clock and marker occupy the same seam on different copies. The archive supplies the enrolled hardware and initial fields. The field advances, local material exposures and preparations are commissioned on it.

## What the energy predicts

Let $f$ be the signed 249→254 flux immediately before opening the occupied–vacant contact. A dressed colour exchange changes it to $f-1$. The difference between the two diagonal energies is $d=((f-1)^2-f^2)/18$ in contact units. The symmetric load cost cancels. The off-diagonal exchange element is $-1/2$. With $\omega^2=1+d^2$, either sharp launch crosses with probability
$$
 P_f(t)=\frac{1-\cos(\omega t)}{2\omega^2}.
$$
The sources match in mean $f$. Exact propagation of all 30 sharp outcomes gives zero field on the receiver seam through advance two. At advance three it has fourteen distinct values. On both independent matched source directions,
$$
 \Delta\langle f^2\rangle=\frac{7}{59049}\Delta E .
$$
These directions span the tested family. In terms of the local neutral reference, $P_f=u-d^2u^2/3+O(u^3)$. Since $d=(1-2f)/18$, it follows that
$$
 \lim_{u\to0}\frac{\Delta P}{u^2}=-\frac7{14348907}\Delta E .
$$
This normalized implication predicts a material load comparison from the weighed source, even when direct counting cannot resolve the effect. It concerns the fourth-order response in contact action. Both sharp launches have the same initial second derivative $P_f''(0)=1/2$ for all sources. Lean verifies the elimination of the reference at fourth order and the finite weighted sum from the equal means and measured second moment. [Formal algebra](ExteriorStock.lean)

| Appointment and local exposure | Higher minus reference crossing probability | Exactly matched-energy control |
| --- | ---: | ---: |
| Advances 0–2, one quarter turn | exactly 0 | exactly 0 |
| Advance 3, one quarter turn | −2.2584940 × 10⁻⁹ | +1.3 × 10⁻¹⁵ |
| Advance 6, one quarter turn | −7.0604703 × 10⁻⁷ | +2.2800 × 10⁻¹¹ |
| Advance 8, one quarter turn | +5.3508319 × 10⁻⁸ | +2.5209 × 10⁻¹² |
| Advance 6, 256 quarter turns | +1.09626162 × 10⁻³ | +3.04701507 × 10⁻⁶ |

The long exposure assumes coherent accumulation of 256 calibrated local quarter turns. A final neutral fraction alone cannot identify the number of turns. For a counting experiment with $2^{25}$ independent preparations per arm, the two-sample Hoeffding radius at 99% is $\sqrt{\log(200)/2^{25}}<0.000398$. Each arm's crossing probability changes by at most half its absolute accumulated exposure error and by at most its preparation error in total variation. These allowances and readout error have to be included when testing the prediction. The table summarizes outward-rounded evaluations of the finite law, without reporting new counted data. The long exposure was chosen after examining the response.

## Does this give an inward drift?

For every sharp source word and dwell, the probability of finding a stock that started at 249 on 254 equals the probability of finding the reversed stock on 249. The dressed reverse remains in the same two-word sector, including its changed electric flux. Consequently a balanced incoherent release has zero net signed displacement for both sources, including during the long exposure. A balanced coherent release can move. Write $Z=+1$ for load one at 249 and $-1$ for load one at 254. Preparing the even or odd eigenword of the dressed exchange gives $\langle Z(t)\rangle=\pm2dP_f(t)$. The signed response reverses with the prepared exchange parity. At the sixth advance and one quarter turn, the higher-minus-reference even-parity result is −2.55800075 × 10⁻⁷ and the odd result has the opposite sign. With the fourth face parked the receiver seam retains zero field and the charged source contrast vanishes. For the neutral marker the two diagonal energies agree on every sharp branch and both source arms give $P=u$ identically.

These controls isolate an electrical change in crossing probability. OW-26 asks how an independently weighed source changes the inward radar acceleration of released masses at different radii. This one-seam guide lacks an independently ranged tracer of free fall, and its signed drift depends on preparation. An operative metric could coexist with this electrical response. Establishing its contribution requires either a separate observer comparison sensitive to universal motion or a theorem connecting the measured source to such a comparison with a law-derived coupling. [Native exterior-gravity criterion and controls](../NEWTON_GEM_AUDIT.md)

Run from the RER repository root.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.exterior_stock.experiment --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.exterior_stock.reviewer
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_26/exterior_stock/ExteriorStock.lean)
~~~

Add `--archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam"` to the first command to reacquire the receiver rows, chamber and face inputs from the pinned run. The reviewer shares the source preparation and archived inputs. It propagates the field by an independent face-incidence recurrence and computes both directions and both parity responses by two-word matrix exponentials. [Primary verifier](experiment.py) · [Independent calculation](reviewer.py)
