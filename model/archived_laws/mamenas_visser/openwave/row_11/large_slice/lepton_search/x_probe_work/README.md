# Probe impulse and work on the held X mark

Observers recorded opposite phase kicks on the original X and separately
read the work store on the same terminal comparison. The independently
clocked probe accounted for the store debit on every retained rung.
The ordinary held turn gave zero local rung work and no resolved shift in
the X phase. This is a finite impulse and work comparison on the prepared
address chart.

## Preparation and records

Replay the held sweep-1, sweep-2 and sweep-1000 bookings of row 6,396,870
in the level-202 10M Mamenas–Visser run. The replay checks 1,488 original
posting bits and 240 terminal bits. Use the port-8 X, its matched clear
stocks and the seven charge-and-link words of the earlier fixed all-plus
return. Its acceptance is 1/64. The equal-amplitude launch, divergence-free
reset and coherent phase reader on these words are supplied preparations.
The hold applies the run's exact ordinary posted turn at the 8–9 seam to
that preparation.
[Original X and link comparison](../x_dressed_translation/) ·
[Held arrival control](../x_short_exposure_work/)

An independent three-mode probe starts at its central phase line. Its
calibration uses a clear stock and the separately booked 6–10 read on
the same dates. Each bank resolves its two adjacent eigenphase spacings
with a two-service comparison. The gaps are 0.568319 or 0.880437 radians
per booked service, with counting radii below 0.003955. The marked X
reference is independently read from the 8–9 booking.

The supplied pulse reverses the sign of the probe's address component
that matches the X word index modulo three. The probe's three Fourier
outputs give the recoil bin (q) in ({-1,0,1}). The joint pulse acts
with a five-rung store on fixed total probe-plus-store rungs. A terminal
observer reads the probe and store separately. The existing dressed
exchange supplies the X phase analyzer and closes no link beyond the
seven-word interval. The record keeps the probe bin, store rung, and the
signed phase outcome or the coherent analyzer's refusal. The two
quadratures use separate replicas.

## Finite implication and controls

- Probe bins (-1) and (+1) each occur on (4/9) of qualified pulses.
  They give opposite dressed one-step phases of (-2pi/3) and (+2pi/3).
  The smallest simultaneous lower bound for the corresponding signed sine
  is 0.59946. Parking the pulse restricts the probe to (q=0). Reading
  the sharp X address and signed links before interference erases both
  phase quadratures.
- Every resolved probe bin (q) has store debit (q) rungs. The independently
  calibrated gap converts that signed debit and the probe's corresponding
  gain in the same phase-rung units. The finite total-rung balance leaves
  zero residual to assign to X on this pulse ledger.
- The native turn preserves the charge address and signed links. Its
  sector-resolved before-and-after work pointers return unchanged on both
  serviced endpoints. The largest absolute held-minus-parked phase in
  the six banks is 0.004958 radians, with simultaneous radii below 0.043536.
  The native turn can change the visibility through orbital overlap. The
  phase comparison keeps the same directed exchange and uses the transported
  local tags at the terminal detector.
- Every conditional sharp link spectrum has the same geometry-fixed field
  energy distribution. Its mean above the prepared reference is 0.752381
  in the field meter's own units. That distribution comes from the matched
  sharp-word comparison, separate from the coherent analyzer.

The finite identities verify the phase calibration of an open directed
shift, the unchanged pointer for a native orbital turn, and the cancellation
of the probe gain and apparatus debit. The ordinary record-compatible hold
here is one booked letter; the phase kick is a calibrated relative phase
on the marked-word chart. A source-linked physical impulse ruler and
a native propagation energy increment on that same free arrival remain
open for the OPH mass-shell implication.
[Finite comparison checks](ProbeWork.lean) ·
[Physical mass-shell increment theorem](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean)

## Replay

Run from the RER root. The [receipt](receipt.json) keeps both independent
simulated count banks per booking, the preparation refusals and the
terminal comparison refusals. The default replay checks its stored
records in place.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.x_probe_work
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lepton_search/x_probe_work/ProbeWork.lean)
```
