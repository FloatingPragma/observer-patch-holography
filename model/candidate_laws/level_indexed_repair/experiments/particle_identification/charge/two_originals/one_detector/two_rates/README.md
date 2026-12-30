# A captured payment changes the relative phase of two paid emitters

**One incoming unit advanced Ada’s emitter by one door. Bea measured a shift of −⅓ turn against a separate reference, at three operating rates.** Delaying Ada’s drive by twelve local motor marks hid the shift at period 36. The period-72 reading recovered it and predicted a **+⅙-turn** reading at period 24 without knowing the delay or its winding. The separate 24-mark run gave that result. A fresh unit supplied at Ada reproduced the turn. A paid reset removed it. [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=two-rate-phase-comparison) · [Registered tests](PLAN.md) · [Independent reader](read.py)

## What changed at the source (1, 2a, 2b)

On the complete Level 0 sphere, stop each of the four single-surplus flights at register 5 immediately before its final payment to Ada (0). Fork this same history. Let 5 pay Ada now, or leave the surplus there until the inquiry ends. A third arm keeps the original at 5 and funds Ada with a local replacement. The other arms send the same replacement budget to a passive bystander. The two donor pockets 6 and 4 have opposite calibrated ternary signs; 12 and 34 both have zero. The original intake and signed calibration were measured separately. [Four original flights and common detector](../README.md)

Bea (11) receives ordinary payments from Ada, motor 18 and reference beacon 14. Each motor turn delivers one of its three payments to Bea. Each beacon job advances its ready door by one position. A motor receipt opens a local interval that closes on Bea’s next motor receipt. Bea reads the relative place of the two emitters in their cycles from **their actual payer identities and order in her own notebook**. No waveform, product phase or charge assignment enters the acquisition. The grants, visit schedule, reference phase and decision to hold the surplus are supplied laboratory settings. All bystanders remain passive during the inquiry. [Native acquisition](acquire.py)

First offer Ada one grant and one job before starting the motor. With the catch present she pays Bea and advances her emitter. Holding the original at 5 makes her first attempt fail. **Both arms now have one unit at Ada.** Give her nine identical periodic jobs. At period three, Bea receives Ada’s subsequent pulses on local motor marks **3, 6, 9** after capture and **1, 4, 7** on the held arm. The +2-slot difference is −1 slot modulo three. Three successive receipts establish the period on each acquisition. [Repeated-emitter books](periodic.json.gz)

| Change relative to the held arm at zero added delay | Period 36 | Period 72 | Period 108 | Held period 24 |
|---|---:|---:|---:|---:|
| Capture, same drive | −⅓ | −⅓ | −⅓ | −⅓ |
| Held, twelve extra marks before the drive | +⅓ | +⅙ | +⅑ | +½ |
| Capture and twelve extra marks | 0 | −⅙ | −2/9 | +⅙ |
| Capture, reset by a witnessed payment, same drive | 0 | 0 | 0 | 0 |

Each entry is a phase difference in turns modulo one. At every setting Bea measures the individual signal relative to payments from 14 before comparing the two preparations. The one-grant local replacement gives the same entries as the capture on each donor. The reset funds Ada’s jobs until she actually pays Bea, bringing the emitters to a common starting side before the motor runs. The two mark backgrounds and two receiving priorities were varied independently. [Slow measurements](slow.json.gz) · [Held 24-mark comparison](held24.json.gz)

## How Bea distinguishes a phase from a delivery time

For a common shift $\chi$ in turns and an added delay $\tau$ in motor marks, the change at period $P$ is $d_P=\chi+\tau/P$ modulo one. At exactly locked periods $P,2P$,
$$\chi=2d_{2P}-d_P\pmod 1.$$
This identifies the phase even when the delay is unknown up to complete cycles. Any two measured phases admit such a fit. The held comparison tests it: $d_{24}=2d_{36}-d_{72}$ modulo one, because $2/36-1/72=1/24$. Its integer coefficients make it independent of the unknown winding. The separate period-108 prediction uses the twelve-mark delay enrolled by the apparatus.

A single paid pulse illustrates the difference. Offer Ada one grant and a job at each of two appointments one mark apart. The incoming unit lets her pay on the first; the held preparation pays on the second. Scan the appointment across every phase of the reference. The shifts −⅓ and −⅙ at periods three and six give **zero** two-rate residual. The two-mark separation doubles the shift in marks. Advancing the reference beacon by an extra paid side before the clock starts gives a frequency-independent third-turn control; its pre-clock payments to Bea agree across the three starting sides. [2,592 scanned settings](books.json.gz)

On Bea’s discrete motor clock all displayed readings are exact. For a continuous interpolation with **uniformly spaced** motor marks and exactly calibrated periods, each signal or reference stamp can lie anywhere inside its recorded interval. A difference of four such stamps has error below two marks, so the inferred $\chi$ has error at most $4/P$ turns by the triangle inequality on the circle. At $P=36$ this is **1/9 turn**, less than half the separation of zero and −⅓. The held 24-mark consistency test has a worst-case combined bin error of $2/24+4/36+2/72=2/9$ turn. Applying these bounds to other clocks requires their own spacing and rate-ratio calibration. A rate-ratio error also leaves a term proportional to the unknown delay.

## What this establishes for OW-01, OW-03 and OW-12

A native capture can control a relative phase which survives a change of observation rate and a calibrated time delay. The source of this shift is identified on the same records: the first unit pays one job and turns a funded emitter. Positive, negative, zero and refill preparations give identical phase readings. Thus even a resolved −⅓ residual alone cannot identify the electric or hypercharge action on an isolated weak component. Such a measurement needs a qualified matter reference that distinguishes the two commands and controls this ready-door effect. The externally driven periodic beam supplies a phase calibration for OW-03. [Electric and hypercharge predictions](../../../ordinary_source/phase_subdivision/common_catch/PHASES.md) · [Weak-component test on the same research programme](../../../ordinary_source/phase_subdivision/common_catch/relative_doors/README.md)

The [four-observer proof](closed_lab/README.md) establishes what any future inquiry can resolve after the same catch while the laboratory receives no further outside payment. The [open-boundary comparison](boundary_probe/README.md) lets Bea pay for further incoming reports and compares what she learns with the deposit kept or withdrawn.

Run `python3 -IBS read.py` to reproduce the result from Bea’s books and verify every bilateral issue, grant, refusal and pre-capture cut. With NumPy and the native compiler, run `python3 -IB acquire.py` with no option, then with `--periodic`, `--slow` and `--held`. The four acquisitions give 3,936 settings on 16 source and detector openings.
