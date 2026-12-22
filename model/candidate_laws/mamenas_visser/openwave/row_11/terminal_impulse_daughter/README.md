# A calibrated terminal material impulse and the charged daughter

Both simulated stations at USB levels 12 and 13 read the charged daughter on the same events as three calibrated, signed Fourier impulse probes. The corrected probe readings balance across the three sites. On the fixed axial parent, the two neutral helicities give the same signed-impulse law and different daughter readings conditional on the same terminal transfer. The measured charge is a material mark on the supplied face. All three target masses remained held out. [Design](DESIGN.md) · [Joint records](records.json.gz) · [Finite readout and budget](TerminalImpulse.lean)

## How the stations calibrate the impulse

Each station independently heralds the circular parent on fresh copies from the same 240 held donor excerpts and retains all refusals. After the three face contacts, it couples one 41-point Fourier rotor to each actual terminal site. Each uses an independent initial offset and sees only its local material sector. The reference is a separately supplied word with one mark at launch. The pulse applies three signed momentum bins per mark of local difference at either polarity. There is no intermediate route input to the probes. Separate known minus-one, zero and plus-one standards confirm the shifts at every offset and polarity. Each calibration uses $2^{28}$ starts. The largest simultaneous 99% assignment-error bound on a single standard is $6.622\times10^{-8}$. [Fourier readout calibration](../../observer_metrology/charge/README.md) · [Held donor provenance](../held_daughter_order/README.md)

The observations keep the neutral herald, three contact signs, all three signed rotor readings, terminal site and orbital daughter on the same events. The replay evaluates the sector-controlled coupling before the orbital projection and checks each supported probe outcome by a complex Fourier amplitude projection. All **3,982,149,432,799 simulated face outcomes** have zero total corrected transfer and agree site by site with the terminal sector minus the initial reference. A far arrival gives charge changes $(-1,0,+1)$ at either field polarity after calibration. Posted service gives zero transfer on every outcome. Summing the rotors preserves the full daughter law. The finite budget follows once the observers establish equal initial and terminal total marks and the individual calibrated shifts. [Executable comparison](measure.py) · [Finite marginal and balance implications](TerminalImpulse.lean)

| Compared records | Simultaneous 99% bound across levels, stations and polarities |
| --- | --- |
| Fixed axial parent, largest signed-impulse bin difference between neutral helicities | Below 0.001061 percentage points per admitted parent |
| Fixed axial parent, identical far impulse and two-minus then plus word, lower circular daughter | Helicity gap above 4.045 percentage points conditional on that impulse and sign word |
| Same axial daughter comparison when the incoming route is recorded | Gap below 0.01004 percentage points |
| Fixed circular parent, plus then minus then plus word and far impulse | Helicity gap above 0.08754 percentage points per admitted parent |

The record banks draw multinomial counts from the checked finite event laws. Exact binomial marginal intervals cover the calibration and compared counts. Per-admitted-parent frequencies include neutral refusals. Conditional daughter frequencies divide by the measured impulse and sign cohort. The circular parent sensitivity control resolves a change in the material impulse frequencies on the same probe. The marked-site coupling yields exactly the same impulse predictions whenever the material-word probabilities agree. It preserves a helicity-sensitive daughter read inside the shared impulse cohort. This joint law supplies a material transfer record while leaving physical species and their independently identified current coupling open. [Previous signed-sector witness](../neutral_helicity_order/README.md) · [Advance and interference separation](../advance_history_reconstruction/README.md)

Read-only replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.terminal_impulse_daughter.measure
~~~
