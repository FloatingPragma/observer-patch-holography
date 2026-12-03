# Does the strict birth start an internal clock?

**The two observers' signed weak correlations show no oscillation after
the strict birth.** One weak Z comparison at launch can start a beat in
a continuous isolated exchange experiment. Increasing the exchange
strength from 1 to 1.5 increases the beat rate by the same factor.

## Birth, waiting intervals and observer records

The Level 2 archive fixes the strict double–vacancy contact at stations
166 and 167 and the four ordinary services that follow. The replay
contracts the two recorded coin alternatives of the native write.
Either coin gives the same weak singlet
$|S\rangle=(|UD\rangle-|DU\rangle)/\sqrt2$ on the two stocks.
The first two ordinary services can temporarily reduce the probability
that both original detectors see a weak stock. The completed ordinary
contacts recover the original joint weak readings. [Native phase
and service replay](../README.md)

For the new comparison, simulate that same weak singlet on two declared
continuous exchange apertures. The first isolates one native internal seam.
The second leaves open all 30 internal seams of the native 12-port cell.
Ports 0 and 1 start occupied and the remaining ports are vacant. Measurements
on each fresh copy occur at one of nine specified generator exposures from
zero to $4\pi$. Both detectors record their X, Y or Z sign, or vacancy.
The registered archive supplies the birth and primary contacts. The
continuous aperture and local weak meters are test settings.

At the isolated contact the observers always find both stocks present.
The strict birth gives an X/X product of −1. The Y/X product and
the mean Z sign at the first detector are both zero through all delays.
With all seams open, the fraction of copies with both stocks at the two
original ports falls to 0.05471 at exposure $\pi/2$. On those occupied
copies the X/X product remains −1 and both clock quadratures remain zero.
This tests phase even when material can leave and return to the detectors.

## What starts the observed beat

The comparison arm reads the second stock's Z sign once at launch and
keeps both outcomes, each of probability 1/2. On the selected copies the
local word is either $|UD\rangle$ or $|DU\rangle$. Both words contain a
singlet and a triplet. For an isolated link the exchange generator is
$g(I-S_{01})/2$. The singlet and triplet accumulate different phases.
After launch the contact evolves with no further pulse or measurement
until the final read. For the $|UD\rangle$ branch the paired observer
records give

```math
\langle Y_0 X_1\rangle=\sin(gt),\qquad
\langle Z_0\rangle=\cos(gt).
```

The opposite launch outcome reverses both signs. At exposure $\pi/2$
with $g=1$, the Y/X product is +1 on the first branch and −1 on the
second. Averaging the branches cancels the signed beat. The disclosed
launch record is needed to predict its direction. Varying $g$ changes
the rate of that same detected signal.

The receipt retains all nine joint outcomes on each setting, including
vacancies. Each histogram uses 32,768 independent simulated starts.
The simultaneous 99% count bound for the signed means and occupancy
frequencies is 0.02601, by Hoeffding and a union bound over 324 estimates.
For each isolated control the two measured quadratures at the first positive
delay give a rate interval on the calibration branch selected by the
known contact settings. The two rates are 0.9939 [0.9471, 1.0408] and
1.4839 [1.4370, 1.5307] radians per exposure unit at strengths 1 and 1.5.
The remaining delays check the predictions of the exact exchange generator.
[Outcome counts and rate intervals](results.json)

## Why opening more exchange contacts leaves the birth stationary in weak phase

The ordered two-stock generator for a seam $e$ is
$\kappa(n_a-n_b)^2+(I-S_e)/2$, with the registered contrast coefficient
$\kappa=8$. Let $R$ interchange the upper and lower stock labels
at their two distinct locations. Each seam term commutes with $R$,
because the diagonal contrast depends on occupation and the swap
permutes both locations. The strict singlet is in the −1 eigenspace
of $R$. Therefore any sum of these seam generators and any ordered
sequence of their exposures preserves that eigenspace. For every fixed
occupied pair, the two weak amplitudes remain $(a,-a)$. Conditioned on
arrival at the two detectors, all local weak joint probabilities are
those of the same singlet. The overall pair-location amplitudes can
still change. The program verifies the commutation term by term and
checks dense evolution against a separate sparse propagator and direct
two-amplitude contractions. [Executable and independent checks](measure.py)

This rules out the tested spin-blind exchange beat as a self-starting
weak clock on the native strict preparation. The rate of the control
is set by exchange strength in exposure units. Applying the OPH
rest-phase theorem still requires an identified rest-energy record
and a proper-time comparison on the same excitation. The Row 2 native
records leave a common one-load energy shift invisible. Neither that
energy assignment nor the booked observer hand fixes the frequency of
an internal signal on this pair. **OpenWave Row 3 remains open.**
[Row 2 energy audit](../../row_02/native_mass_identifiability/README.md) ·
[Lean rest-phase theorem](../../../../../../Lean/Geometry/InternalClockRestFrequency.lean)

## Can the observer's modular flow supply a weak phase?

Use the released weak observables the two stations can compare. The
strict-write replay predicts plus and minus with equal probability for
each local X, Y and Z setting. These six single-station probabilities
fix the reference to $I/2$ on either accessible weak doublet. For this
reference the modular action fixes all its weak observables.

A sequential instrument shows how this would appear in recorded signs.
Read X, wait modular interval $u$, then read X or Y on matched copies.
With a faithful diagonal reference $(p,1-p)$ the paired sign means
are $\cos[u\log(p/(1-p))]$ and $\sin[u\log(p/(1-p))]$. The native
weak reference gives $(1,0)$ at every interval. Supplied bias controls
produce rates $\log 2$ and $\log 3$ in modular units. The script
computes these from the sequential projector instrument and verifies
the predicted signed counts. No archived record supplies the delays
in that instrument. [Modular readout and compared signs](modular-readout.json) ·
[Executable](modular_readout.py)

This test concerns the weak doublet as an observable algebra. A larger
observer algebra may support a nontrivial hand in other observables.
The booked two-mode material hand already gives a measured phase on that
different interface. To use the observer's modular parameter as proper time
for Row 3, an observer needs a calibrated correspondence between that
parameter and its recorded hand, alongside a recurring signal from
the excitation. [Observer clock comparisons](../../../v3/CLOCKS.md)

## What can oscillate after the ordinary recorded formation?

The preceding weak test asks about spin correlations at two fixed ports.
The same strict birth fixes the pair's initial locations, which lets
its subsequent motion carry observable phase differences. We left all
30 seams of the one-cell exchange aperture open and compared each
port's vacant, upper or lower reading after a delay. Both weak signs
are recorded at the end. The launch uses only the ordinary strict
formation record. On these records the pair is adjacent in 100% of
copies at launch, 99.3560% at exposure $\pi/2$, 98.9944% at $3\pi$ and
99.3484% at $4\pi$. The simultaneous 99% half-width is 0.053 percentage
points on 16,777,216 simulated starts per setting. The independent
booked hand provides cosine and sine click records paired with the
addresses. Both copies of the hand use the same assigned exposure as
the pair. [Paired location and hand counts](separation.json) ·
[Executable comparison](separation.py)

The closed single-link control stays adjacent with probability one.
The full-cell aperture has several distinct frequencies in the
adjacency probability. This follows exactly without a numerical
frequency fit. A constant plus one sinusoid would satisfy
$P''(0)P^{(6)}(0)-(P^{(4)}(0))^2=0$. Direct integer matrix
multiplication gives the derivatives $-2,529,-142951$ and a discrepancy
of $6061$. Adding a common energy to the two-load sector leaves every
compared location probability unchanged. The observed modulation is
set by differences between spatial exchange modes. The pilot frequency
decomposition found individual terms below one percentage point and
therefore used tighter count bounds for this replay. This test gives
a signal initiated by ordinary formation on the specified continuous
aperture. The archived native primary services restore the input at the
tested completed cuts.

OPH's rest-phase mechanism is a separate comparison. Its proper-time
action theorem gives phase $-mc^2\tau/\hbar$ for an excitation with
the identified mass and timelike frame. Two coherent alternatives of
the same tagged excitation can compare a phase difference
$-mc^2(\tau_1-\tau_2)/\hbar$ when their proper durations are
independently read and the router and reference phases are accounted
for. The separation experiment compares evolution at specified model
exposures. It leaves the same-tag proper-time interference measurement
and vacuum-referenced energy attachment open. [Proper-time window
theorem](../../../../../../Lean/Geometry/ProperTimeInternalAction.lean#L366)

## Replay

From the RER root use the project Python environment.

```sh
OPENBLAS_NUM_THREADS=1 python -B -m model.candidate_laws.reciprocal_seam.openwave.row_03.exchange_clock.measure --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_03.exchange_clock.modular_readout --verify
OPENBLAS_NUM_THREADS=1 python -B -m model.candidate_laws.reciprocal_seam.openwave.row_03.exchange_clock.separation --verify
```
