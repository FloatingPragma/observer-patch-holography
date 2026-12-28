# A phase-sensitive receiver passes the held sign test

On the prepared Level 202 sphere, two pulses each nearly cancel a common reference at receiver 160. From those paid readings alone, the common additive-detector model requires the two pulses together to give power **above 3.75287**. Observer 1601 then bracketed their held power **above 3.999 and at most 4.001**. This identifies the positive mutual overlap of the two detected pulse responses. Replacing the entire reference flight with its last payment preserves all the reports. [Registered comparison](PLAN.md) · [Paid books](books.json.gz) · [Level 0 comparison and finite sign theorem](../../../../../openwave/charge_profile/sign/README.md)

### 1, 2a and 2b · What the observers measured

R is the original unmarked capture from 1940, arriving at 160 via 417 after sixteen ordinary payments. E and T are independently switchable one-unit payments on the same 417→160 bond, arriving six and nineteen receipt intervals later. A closed slot is filled by an actual payment from the uncoupled clock payer 167. Observer 160 therefore reaches its twentieth credit in all eight settings. The four-dwell pickup advances on each incoming credit and receives a unit impulse only from 417. Its advance was independently calibrated at 2603. The readout compares each power with twelve fixed thresholds; 1601 receives from 160 before 1606 for yes and in the reverse order for no. Each comparator has its own copy and the same reporting budget.

| Enabled shutters | Power bracket from paid threshold orders | Power with a phase reset between inputs |
|---|---|---:|
| None | 0 to 0.001 | 0 |
| R, E or T alone | (0.999, 1.001] | 1 |
| RE | (0.05, 0.05625] | 2 |
| RT | (0.045, 0.05] | 2 |
| ET, held | **(3.999, 4.001]** | 2 |
| RET, held | (1.10, 1.11] | 3 |

The reset column gives the independently predicted powers; 1601's threshold orders confirm the corresponding intervals. Both the original 1940 reference and a local one-grant 417 replacement are tested with every R-open shutter. Each R-closed shutter is a shared reference-off exposure. A full turn at 417 or 167 pays three doors. In the R-open arms, one grant at each of the unused vacancies 1943 and 1992 compensates for the initial flight grant replacing a three-payment clock turn. The two deposits produce no tickets. All arms use 60 units above the common opening, before the fixed reporting budget. Widths 15 and 16 reproduce the same 288 paid reports.

### What the reference data already require

Let \(r,e,t\) be the fixed responses to the three incident pulses in a common positive detector, with the power equal to the squared norm of their sum plus a common nonnegative background. The thresholds bound the background by 0.001. The background-subtracted single powers are therefore between \(L=0.998\) and \(H=1.001\). The two reference-pair powers are at most \(D=0.05625\). For either \(j=e,t\), the real overlap with \(r\) is at most \(-s\), where \(s=L-D/2\). Each response therefore has a parallel component with squared length at least \(s^2/H\), pointing opposite to \(r\). Its perpendicular component has squared length at most \(H-s^2/H\). Cauchy–Schwarz gives

\[
 \operatorname{Re}\langle e,t\rangle\ge 2s^2/H-H>0.87843,\qquad
 \|e+t\|^2\ge 2L+2(2s^2/H-H)>3.75287.
\]

All inputs to this bound are reporter orders from the first six shutters. The acquisition checks it independently with each reference before admitting either held case. As a separate consistency check, adding the measured three pair powers and the blank, then subtracting the singles, puts the triple power between 1.091 and 1.11125. The independent four-dwell calibration, including its half-code uncertainties, predicts the tighter ET interval [3.999761, 3.999833] and RET interval [1.103286, 1.103524]. [Independent calibration and finite error bound](../README.md#a-held-receiver-can-distinguish-two-input-periods)

This answers the microscopic team's **detector** challenge: the earlier common-reference count at receiver 11 failed its held prediction, whereas this mounted coherent receiver passes. Here all three enabled impulses have the same applied amplitude. Their spacings give opposite overlaps with R and positive overlap with one another. A local last-link replacement passes equally well. Measuring an electric sign would require an identified target, a known signed electric standard, common momentum transfer and control of other amplitudes. A separate inquiry can already distinguish these two reference preparations on their later routes. [What a different inquiry detects](../inquiry/README.md)

Run `python3 -IBS read.py` to decode the bilateral books, certify the reference bound and check the independent predictions. Run `python3 -IB acquire.py` with the native dependencies to repeat both collars in calibration-then-held order.
