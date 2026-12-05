# A signed Level 13 pulse arrives, but it does not retain a single flight delay

Observer 0 and neighbour 67108864 share a seam on the launch pentagon.
The observer teams on closed enrolled faces combine their signed seam
readings into one circulation per face. On the recorded chart, the
source, near receiver and held receiver are face indices 0, 2, and 4.
A separately rebooked 31-face control retains the launch pentagon
but admits a low free band. The frozen route there uses faces 0, 1, 4,
and 6. Select the held receiver by farthest graph distance and break
ties by face index, before producing signed outputs. The aperture
receipt gives the actual native owner addresses.
[Seam, enrollment and band](aperture.json)

## A signed comparison on native field operations

A booked circuit carries a charged stock around the launch face and
returns all stocks to their initial places. The parked, clockwise and
counterclockwise trials use the same separately prepared, balanced
charge reference. They do not claim an absolute flux in the natural
archive. After the winding the native electric field evolves without
driven replies. The recurrence for the joint signed circulation
difference `g`, with face incidence matrix `C` and `K = CᵀC`, is

```text
g(0) = 3 K e_source
g(1) = (I − K/9) g(0)
g(n+1) = (2 I − K/9) g(n) − g(n−1)
```

An independent exact run of the stock and electric operations agrees
with all 28 observed samples on every face. The two launch signs yield
opposite signed changes. Exchanging source and held receiver gives
the same 28 cross-readings in each chart. This is reciprocity of the
registered finite stencil and detector, not a demonstration of
stationary light travel. The near face shares a seam with the launch,
so its first nonzero reading can be at the launch update itself.
[Signed traces and native replay](flight.json)

| Comparison | Recorded six-face chart | Rebooked 31-face chart |
| --- | ---: | ---: |
| Held first nonzero update, predicted and read | 1 | 2 |
| Next sample divided by first, transported from near receiver | −1/9 | 0 |
| Next sample divided by first, actually read at held receiver | 11/9 | 34/9 |
| First held reading of the opposite mark, no added wait | 6 | 7 |
| First held reading of the opposite mark, add two source updates | 8 | 9 |

After aligning first nonzero responses and canceling any constant
receiver gain, a single exact translation of the near waveform predicts
the same normalized readings at the two receivers. It fails at the
very next sample in both trials. Near and held data therefore do not
qualify the tested broad pulse as a simple delay standard, even when
its first nonzero readings progress as the stencil predicts. In the
wait control, subtract the independently recorded first-winding
waveform. The residual second mark changes sign and all its samples
move by the prescribed two updates. The control times a programmed
comparison, without assigning physical duration to an electric step.

## Could the two test frequencies rescue the delay?

There is a second, exact control for a **steady off-pole particular
solution**, not a measurement of a freely flying packet's phase.
On this fixed, finite lossless aperture, a harmonic drive at
`λ = 18(1 − cos ω)` produces a shared complex factor times the real
vector `(K − λ I)⁻¹ K e_source`. Solve this equation for the two
predeclared values 1/2 and 3/4, and divide by the source circulation.
The near and held phase factors are real and have the same sign as
one another at both frequencies. In the rebooked control both ratios
switch sign together at the second frequency. This comparison shows
no relative phase delay for those steady responses even though the
first nonzero pulse readings differ. It does not exclude a qualified
transient or a different optical channel, and it does not identify a
proper clock, a comoving endpoint, or an expansion rate.
[Exact rational phase factors](flight.json)

```sh
python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_28.volume_readout.level13_field_signal.flight --verify
```
