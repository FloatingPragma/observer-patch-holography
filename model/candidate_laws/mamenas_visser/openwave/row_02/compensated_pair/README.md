# A connected phase test with both marks retained

The two level-13 stations compare a mark held at its source against the same mark moved to either of two local reference ports. Every preparation has one mark at each station. All four registered connected phase intervals contain zero. A supplied pair penalty is resolved at its declared placement, including when it acts solely between the references. The same finite phase table admits two assignments of the interaction cost. Absolute rest work therefore requires a calibration of the compensating references. [Design](DESIGN.md) · [Original-denominator counts and calibrations](records.json)

## Paired source and reference readings

Enroll port 1 in each of owners 185 and 1642. The native sphere archive supplies the original singletons, their marked rays, the eligible comparison ports, and the reciprocal incidence along the survey. Exact matching against the USB formation archive verifies the source excerpts. The owners are 77 reciprocal gateway hops apart. Each reserve at port 0 or 5 uses the same prepared clear ray. Compare the two preserved native source rays and a matched repetition with the first source ray at both owners. These comparisons use staged copies of archived material. [Formation cohort and locality](../local_rest_work/README.md)

At the second owner, keep the opening sign and read the mark's address after the retained comparison. Half the trials keep the original position and half reach the reference. At the first owner the opening sign leaves the occupation alternatives coherent. Each native local turn acts identically on both endpoints of its booking. The terminal sign read, multiplied by the opening sign, gives the cosine of the intervening relative phase. In a separate count bank the supplied quarter-turn plate gives its sine. This comparison keeps every sign and placement on the original denominator. Both simulated observers independently calibrate the imposed phase standard at approximately 0.2300 radians per comparison period and record 4,194,304 starts for each quadrature setting in each panel.

For active port index 0 and reference indices (i,j), the connected reading in radians per comparison period is

$$
D_{ij}= (\phi_{ij}-\phi_{0j})-(\phi_{i0}-\phi_{00}).
$$

The full sign law verifies that the two within-inventory relative phases are the arguments of the measured quadratures. Adding any constant shared by the two-mark preparation cancels, as does adding a phase independently at either station. The calibrated sign pointers borrow a rung on a minus and return it on reset for each sign word. Their separate clocks read the rung spacings. The plate and the timing controls are commissioned parts of the readout. These records establish the connected phase and sign work on that finite comparison.

| Test | Envelope for the four connected phases across stations and source preparations |
| --- | --- |
| Registered local bookings | [−0.014019, 0.012120] |
| Shared two-mark phase of 0.73 | [−0.012935, 0.012937] |
| Independent address phases at the two owners | [−0.012512, 0.012333] |
| Active-pair phase of 0.23 | [0.216455, 0.242713] |
| Reference-pair phase of 0.23, selected left/0 and right/5 | [0.217138, 0.240395] at the selected reference pair |
| Same reference-only intervention, three other comparisons | [−0.013217, 0.012157] |

All listed intervals include the calculated detector-law values. The endpoint counts have simultaneous 99% coverage under the supplied simulated detector law. The envelopes propagate both quadrature uncertainties. One can verify the complete trajectory of each sign branch and count calibration from the receipt.

## What the reference must establish

The finite rectangular identity reconstructs the joint placement phase from the four connected readings up to one function of each station's independent address. Thus the zero mixed phase establishes separability on the registered comparison grid. This says exactly which spatial dependence the two-reservoir comparison could have detected. A second completion gives a useful check on the limit. Assign a phase $u$ to the pair when both marks are at their active ports. Alternatively, assign it when both are anywhere in their respective reference ports and add $u$ for each mark at an active port, subtracting $u$ from the common phase. The two assignments produce **identical phase tables on all nine arrangements**, hence the same exact laws for every recorded quadrature, including the local and joint sign statistics.

If the generator of the measured phase is fully calibrated to complete work, the interaction work attributed to the active pair is the observed connected work plus the two active/reference terms minus the reference/reference term. Independently bounding these three reference terms gives a bound on the active-pair work with the sum of the four errors. Closing OW-02 by this route requires an independent bound on those three complete work terms and a verified phase-to-work calibration on the same held apparatus. A genuine common neutral conversion is another way to establish the independent reference. [Checked rectangular reconstruction, ambiguity and error bound](CompensatedPair.lean) · [Previous reverse-loading test](../reversible_charging/README.md)

## Replay

From the repository root run

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.compensated_pair
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_02/compensated_pair/CompensatedPair.lean)
~~~

Append `--archive '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'` to the Python command to authenticate the source excerpts directly. The full archive does not need to be copied.
