# A distant observer reads the work delivered to the optical field

At 249 the published two-reading histograms suffice to recover how much electric-field energy the booked exchange at 203 added to the whole three-face aperture. The two switched preparations change the **work delivered by this contact**. The source-dependent work effect reverses sign with the contact dwell. Sources with equal independently weighed chamber energy also change the work. [Result and event table](result.json) · [Replay](experiment.py) · [Original detector histograms](../../row_27/tagged_clock_survey/material_scattering/result.json)

## Work from a local stock outcome and two flux readings

Use the Level 202 radius-7,904 cut, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The native free step on the active oriented seam–face incidence $C$ is $b'=b-hC^TF$, $F'=F+hCb'$, with $h=1/3$ and unit face weights. Here $F$ is the signed flux in charge-thirds. Expressing the paper’s electric and magnetic readings as $F/3$ and $b/3$ matches the chamber's electric-energy convention $F^2/18$. In those contact units the free step conserves
$$
H(F,b)=(\lVert F\rVert^2+\lVert b\rVert^2-hF^TCb)/18 .
$$
This identity holds for the finite incidence used by the apparatus. The third term is required because the magnetic readings are staggered by half a step. [Field-share and transfer conventions in CQG PR 6](https://github.com/muellerberndt/cqg-paper/blob/a44584581f084559660d694a8784d7d050d2dcee/research/hostile_response/native_share_limit.tex) On either booked aperture this quadratic form is positive definite. The face Gram matrix $C^TC$ has diagonal six and at most two off-diagonal entries of magnitude one per row, so its largest eigenvalue is at most eight. Completing the square gives $18H=\lVert F-hCb/2\rVert^2+b^T(I-h^2 C^TC/4)b$, with the second coefficient bounded below by $7I/9$ at the registered step.

Observer 203 takes its oriented flux on 203–200 at two consecutive reads. Write $F_-$ and $F_+$ for the results. The intervening free step gives $h(Cb)_s=F_+-F_-$ at the seam. The faces then hold while the contact acts. The local stock outcome records either $j=4$ signed units of added current or $j=0$. Substituting $F_++j$ on that seam alone into $H$ gives the exact change
$$
 W=\bigl[j(F_-+F_+)+j^2\bigr]/18 .
$$
A fit, a smooth field, and a synchronization of clocks are unnecessary for this finite identity. The replay calls the native field integrator for the local flux readings. A separate incidence calculation evolves every edge and face on the named openings, evaluates total $H$ on each branch, and checks its free-step conservation before and after the exchange.

## What 249 can weigh from its own records

On the original three-face aperture 248 either sends its registered mark ($a=1$) or leaves out the launch ($a=0$). At the first read 249 receives $-a/9$ on 202–249. At the second it receives $x$. For every one of the thirty source words these are the negatives of 203's two fluxes. The shared face advances both seams with opposite incoming orientations. From $x$ and the following local flux, 249 decodes whether the exchange occurred by the earlier calibrated two-read decision. Its work score is zero when 203 kept its stocks and $[4(a/9-x)+16]/18$ when they exchanged. A single exchanged blank copy deposits between $632/729$ and $658/729$ contact units. An exchanged tagged copy deposits between $692/729$ and $718/729$. The launch and forced-exchange supplies are part of the commissioned apparatus.

In each source arm subtract the blank work from the tagged work, then compare the higher-energy arm with its reference. At the existing two calibrated dwells the results are:

| Action at 203 | Mean work contrast predicted | Estimate from 249's published counts | Simultaneous 99% interval | Prediction on sources matched in energy |
|---|---:|---:|---:|---:|
| 120 | +0.01707497 | +0.01670791 | [+0.01424925, +0.01916658] | −0.00166850 |
| 540 | −0.02381052 | −0.02364184 | [−0.02610051, −0.02118317] | +0.00492119 |

All values are contact units. The record also gives the blank and tagged source contrasts separately. The Hoeffding intervals use the actual range of per-copy scores and $2^{21}$ copies per arm per launch. They cover all six reported histogram comparisons jointly and allow the registered $10^{-6}$ dwell and $10^{-7}$ total-variation preparation tolerances. The counts are the original simulated acquisitions. For a physical meter the original binary decision tolerates absolute flux error up to $1/32$ per reading. Conditional on that decision and the calibrated first reading, the exchanged-copy work has an additional absolute error of at most $2|\delta x|/9$.

Parking the contact gives exactly zero work. Forcing the exchange on every copy gives zero **source contrast** despite positive work on each exchanged copy. With the native charged dwell the incident flux changes how often the exchange occurs. This is how the independently controlled chamber opening changes the work supplied by the apparatus. The measured chamber-energy contrast is 0.01440476 contact units. The experiment does not identify that energy with the work supplied at 203 or with gravitational mass.

## The clocked return on the same chamber

For the four-face 53→249→53 run, use the receiver-clock installation and balanced launch of the timing test, including all the corresponding currents. Apply the local work formula at the next 203 contact. On the tagged arm at action 120 the weighed source switch changes the predicted mean deposited work by −0.01594306 contact units. Subtracting the blank-arm change gives −0.00039630. The independent home clock still records 6/5 exchange radians in both sources for either stock outcome. The four-face work figures are enumerated predictions. The three-face 249 work decoder belongs to its original opening. [Two-clock return and delay controls](../../row_27/tagged_clock_survey/clocked_echo/README.md)

PR 6 proves a screen energy-density and energy-current limit for smooth data on a regular refining honeycomb. The four booked faces here have respectively 2, 2, 1 and 1 active face neighbours, with 18 of 21 edges incident on only one active face. The finite work result uses the conservation identity before taking a limit. Inferring source-generated 3+1 curvature still requires identifying independently measured stress and a geometric response in the same region.

From the RER root run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.gravity_submissions.field_work.experiment
~~~

Add `--archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam"` to reacquire the source and receiver aperture. [Finite algebraic identities](FieldWork.lean)

The [Lean proof of the local and remote work formulas](FieldWork.lean) checks the algebra for arbitrary flux and current after the free-step reading is identified. The direct branch-by-branch reconstruction above checks that identification on the aperture.
