# A signed Level 13 field signal separates travel from reporting

**The two named observers can read a released field signal, but the
tested signal does not give a prompt echo from a freely moving beacon.**
This is a bounded instrument test on release `20261203-electric-seams-v1`.
It provides neither a proper-time echo nor a Level 13 expansion rate.
It needs no global clock and no new Level 202 simulation.

## What observer 0 and its neighbour compare

Observer 0 and neighbour 67108864 share one fully enrolled face.
The connected archived aperture has six faces and 28 seams. On fresh
balanced replicas of that wiring, charge winds around a separate face
that contains neither receiver, then returns to its starting stock
position before the field is released. Both receivers compare their
oriented seam read with the matched blank. Their first nonzero
differences are **−2/27 and +2/27** at sample 2, in units of $e/3$.
Reversing the launch reverses the difference. No free kick means no
remote difference. An exact recurrence independently verifies 476
signed seam samples against the native update.

Deliberately withholding the detector report changes its publication
from sample 2 to 4, without changing what it read at sample 2. The
separately sampled commissioned hands resolve the booked reporting
wait in [0.33119, 0.34807] exposure units at 0 and
[0.33077, 0.34770] at 67108864, with simultaneous 99% coverage on the
stipulated replica model. These exposures are not proper seconds or
an independently measured travel speed. The earlier material-book
comparison separately moved its return from version 3 to 5 by
waiting at the neighbour. The field and material comparisons have
separate clock protocols. No material version is converted to a field
sample, nor is a field sample converted to a Planck tick.
[Signed readout and fresh hand counts](named-signal.json) ·
[Earlier booked report experiment](../LEVEL13_TRIAL.md)

## Where the ruler stops working

- **The native aperture is too small for this particular long-wave
  band.** An exact finite bound rules out any local free mode with
  $0<\lambda\le1$. The smallest correction within the declared
  radius-three chart needs seven extra bookings. Rebooking all
  fifteen gives a stronger 31-face positive control. Both are
  alternative instruments, not measurements on the archived
  enclosure. [Aperture, signed enrollment and exact bounds](APERTURE.md)
- **A low mode alone is not a ruler.** The passive impulse is
  reciprocal on a held reversed path. The first permitted signal time
  can be predicted but the next sample already disagrees with a
  delayed, rescaled copy of the near signal. Two exact fixed-tone
  controls also give the same near–far phase despite distinct first
  onsets. Replaying the earlier Level 202 shaped input without
  retuning puts about 99.20% of the control's squared free magnetic
  mode amplitude in the selected band, by spectral decomposition.
  The exact inertia of $K-I$ counts just **one** mode in that band
  in the 31-face control. Its band-only free waveform factorizes into
  one temporal oscillator times a fixed spatial profile. That profile
  provides no frequency-dependent phase from which to read a group delay.
  Any smaller selection of these same faces has at most one such
  mode by principal-submatrix interlacing. More booking choices within
  this fixed aperture cannot supply a multi-mode packet in that band.
  Even there the first aligned comparison predicts 1 for the next
  normalized sample while the held tap reads 43/9. Moving the whole
  launch by 24 updates reproduces all 168 aligned readings exactly.
  This rejects that exact translated-trace interpretation. It does
  not exclude all approximate group-delay readers, all carriers,
  or an effective metric on another construction.
  [Reciprocal impulse and phase controls](FLIGHT.md) ·
  [Frozen-shaped input and held output](band-packet.json)
- **The tested moving stocks are not mirrors.** Moving either a
  charged or neutral stock on the named seam changes other readings
  but leaves the signed incident-pulse response unchanged on the
  fixed chart. The circuit control can resolve a change in propagation
  when a face is removed. A single intensity-only comparison falsely
  suggests reflection by mixing pilot and changing background.
  [Exact matched-motion and reflector controls](MIRROR.md)

## Where this leaves the expansion test

The data establish an independently identifiable signed signal and
a distinguishable reporting hold. They do not certify a calibrated
proper clock, a comoving emitter or a native phase-preserving mirror.
The matching stock trajectories on a common fixed chart cannot repair
the latter premise by more sampling. The smallest alternative is a
stable, independently emitting beacon with verified freely comoving
motion. Compare four receptions at equally spaced events on the
central proper clock. On the constant-$H$ branch, the first three
inverse frequencies predict the fourth without a common clock zero.
A flat source with an imposed chirp passes the same four readings, so
source carrier stability is a separate held control. There is already
an exact positive and adversarial control for this alternative in
[the mirror audit](MIRROR.md#a-smaller-replacement-if-no-native-mirror-is-available).

No Level 8/10 vacuum ladder was fitted. Qualify one route or prove the
same calibrated horizon attachment before inferring a Level 13 or
Level 202 rate. The fixed-capacity theorem is unaffected by the
light-instrument result.
[Same-clock rate implication](../../expansion_packet/README.md) ·
[Scale ladder and same-horizon conditions](../../LEVEL_SCALING.md)

From the repository root:

```sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.volume_readout.level13_field_signal
python3 -B -O -W error -m "$p.aperture" --verify
python3 -B -O -W error -m "$p.minimal_rebooking" --verify
python3 -B -O -W error -m "$p.named_signal" --verify
python3 -B -O -W error -m "$p.flight" --verify
python3 -B -O -W error -m "$p.band_packet" --verify
python3 -B -O -W error -m "$p.moving_mirror" --verify
```
