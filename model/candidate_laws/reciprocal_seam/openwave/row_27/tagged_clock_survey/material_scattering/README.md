# A tagged field changes at a separate receiver after scattering from matter

Observer 248 sends the same electrical tag past a charged contact at 203. Observer 249 reads the outgoing field. Changing the prepared chamber source changes the tag above its own blank. The change reverses sign when 203 holds the contact longer. A particular combination of three launches has an exact response proportional to the independently weighed source energy. The first tagged arrival stays fixed. [Raw records and finite checks](result.json) · [Replay](experiment.py)

## What reaches observer 249

Use the 52–40 chamber on the Level 202 radius-7,904 cut of release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The six source owners use the two earlier stationary matched preparations and the same colour completion. A sharp stock reading opens the chamber on each copy. The mean five-contact energy contrast survives that reading for the tested mixtures. Material exchanges of the source are then parked. The three electric faces and all the bookings are common to both source arms. These are commissioned operations on archive-mounted material. [Source preparation and independent energy](../../../row_26/tagged_mass_response/released_source/CENTRAL_VARIANCE.md) · [Clock and dwell calibration](../rate_identification/README.md)

On a tagged copy 248 and 251 exchange their sharp stocks. On a blank copy they retain them. After two face updates, at 203's fifth local mark, the charged 203–200 contact receives flux $f+q$. Here $f$ is the blank reading and $q=7/27$ in charge-thirds. Delaying the launch by one face update gives $q=1/9$ at the same mark. The blank gives $q=0$. These increments hold for all thirty source words. The faces now wait while 203 and 200 book a fixed contact action $t$. They read their stocks and park the contact. A weak-to-colour exchange deposits four units of signed current. The isolated two-word generator gives the exchange probability

$$p_{f+q}(t)=\frac{1-\cos(\omega t)}{2\omega^2},\qquad
\omega^2=1+\left(4(f+q+2)/9\right)^2.$$

When the faces advance again, that exchange adds exactly $4/9$ to the field 249 reads from 202. On separate copies a parked contact and a full exchange give the two calibrations. Conditional on either of those fixed choices, the early tag has the same transfer in all thirty words. Under the charged dwell, the incident flux changes how often the actual material exchange occurs. This produces source-dependent transmission on a fixed booking.

## An exact prediction from the weighed source

For each source arm let $Y(q,t)$ be the mean incoming field at 249, less its mean for the same launch with the contact parked. Then $Y=(4/9)\langle p_{f+q}(t)\rangle$. Form the second divided difference in $q$ on $0,1/9,7/27$ by subtracting the two consecutive slopes and dividing by $7/27$. Let $\Delta$ compare the source preparations. On the two-dimensional family of matched contrasts, both total probability and mean incident flux agree, and $\Delta\langle f^2\rangle=(7/729)\Delta E$. The verifier checks these identities on both independent selector directions directly from the dephased thirty-word chamber; the earlier source calculation gives the dimension and its constraints.

For a fixed incident flux, $p^{(6)}(0)=\omega^4/2$. Taking the second divided difference of $(4/9)p^{(6)}(0)$ gives the polynomial

$$\frac{1024}{19683}f^2+\frac{352256}{1594323}f+\frac{13883456}{43046721}.$$

Consequently $\Delta [0,1/9,7/27]_q\,\partial_t^6 Y(q,0)=(7168/14348907)\Delta E$. Its sign and normalization follow from the chamber, the material exchange and the propagated current. $E$ is measured in five-contact energy units, $Y$ in charge-thirds, and $t$ in locally calibrated contact action. These derivatives describe the exact finite-dimensional dwell law. The count experiment below uses finite dwell differences and does not estimate a sixth derivative. A physical implementation would have to qualify its local long-dwell calibration. [Lean check of the polynomial and signed-source implication](ScatteredTag.lean)

## A two-reading detector and its controls

On each copy, 249 retains the incoming flux $x$ just before the dwell and $z$ after the next field advance. For the early tag or its blank, write $a=1$ or $0$. With all thirty source words admitted, $z-3x-314a/729$ lies in $[-29,44]/729$ for an unchanged stock at 203 and $[295,368]/729$ for an exchange. Comparing it with $2/9$ decodes the event. Each raw flux can have absolute error up to $1/32$ in charge-thirds without changing the decision. The final flux alone has an exactly overlapping outcome in both classes on each launch setting. The receiver never needs the source word or 203's private outcome.

Use the earlier held mixture, one third of the first and two thirds of the second matched source contrast. Its independently weighed energy difference is 0.0144047586 contact units. Define the reported field change as the higher-minus-reference difference of the early tag above the corresponding blank, after one further face advance. The fixed direct term cancels. The finite-dwell comparison reuses the earlier clock settings and was analyzed retrospectively.

| Contact action at 203 | Predicted change at 249, charge-thirds | Simulated simultaneous 99% interval | Exactly energy-matched control |
| --- | ---: | ---: | ---: |
| 120 | +0.00823272015 | [+0.00701819, +0.00914511] | −0.00080597683 |
| 540 | −0.01200666495 | [−0.01299160, −0.01086467] | +0.00224100498 |

Each bank has $2^{21}$ fresh virtual copies. The raw two-reading histograms, tag, blank and both source arms are in the receipt. Multiplying the decoded exchange contrast by the independently calibrated $4/9$ gives the transmitted field contrast. The simultaneous Hoeffding bounds allow $10^{-6}$ absolute dwell error and $10^{-7}$ total variation in each source preparation. The weighted control mixes the two matched directions with opposite signs, using their independent energies to make their energy contrast exactly zero. The finite-dwell signal still changes. A single finite-dwell amplitude therefore cannot be a function of the chamber's total energy alone.

The early tag first changes 249's record by $-1/9$ in both sources, before the material dwell. Withholding emission for one field update produces zero at that first read and the response one appointment later. At 249 the two booked taps read opposite outward currents on the same face. This comparison supplies one directional channel and no angular deflection. The finite implication establishes a material contribution to a received signal. OW-27 still requires the same source to predict light bending and a proper delay or clock shift on one geometry.

Run from the RER root.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.tagged_clock_survey.material_scattering.experiment --verify
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_27/tagged_clock_survey/material_scattering/ScatteredTag.lean)
~~~

Add `--archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam"` to the Python command to reacquire the material, source and face inputs and verify the live manifest.
