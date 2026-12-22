# What do the same two contacts measure about the resting electron candidate?

Two simulated laboratories each matched all four unfiltered sphere returns to their own independently calibrated optical standard using the signs of two native SWAP comparisons. Both laboratories also recorded the energy delivered to the same receiver in those trials. With the common contact turn undone, every standard took half a rung on average, including the detuned ones. With the actual registered turns left in place, every source gave mutually incompatible estimates of the lower energy gap needed to balance the two endpoint meters. **The timing match is established on the booked returns. OW-02 and OW-03 remain Partial.** [Matching and deposits](results.json) · [Uncompensated energy balances](bare-results.json) · [Submission criteria for OW-02](../submission/CLAUSES.md) · [Submission criteria for OW-03](../../row_03/submission/CLAUSES.md)

## What the observers compared

The donor was each of the four unfiltered level-13, cell-0 returns after its two archived formation sweeps. The receiver started cold in the same occupied triplet. Between the two retained SWAPs, the donor received its previously posted 84-appointment weak word, and the receiver ran on an independent optical spacing. The waiting times were zero, one and eight chart radar round trips, with 64 whole words per round trip. Four phases were offered independently on the receiver. Both terminal labels and both comparison signs were read on every start. The control stocks for the native drive used all their self-comparison signs. This is a repeated experiment on four archived preparations. Each station's millions of shots per setting are simulated multinomial draws from the joint instrument. [Machine-readable receipt](RECEIPT.json) [Source and resource pins](SOURCE.sha256) · [Timing and receiver design](DESIGN.md) · [Two actual endpoints](instrument.py) · [Native law](../../../SPEC.md)

The independent optical calibration weighed a positive circular component on a supplied recoil guide. Each station used all four earlier calibration intervals and tried every spacing on every donor. The receiver's energy rungs and its phase operation use the same assigned optical calibration. The original donor field was replayed after the first comparison, including on its conditional output. The orbit here is a posted source and timing protocol. [Optical instrument](../../observer_metrology/mass/README.md) · [Reference and earlier scope](../../row_03/weighed_return/passive_reference/TIME_BALANCE.md)

| Original port | Timing match at both stations | Angular frequency in radians per radar round trip, envelope of A and B | Lower gap required by one bare-contact setting at station A | Upper bound from another setting at A |
| --- | --- | --- | ---: | ---: |
| 1 | Optical standard 1 | 0.76883–0.77084 | ≥0.8353 | ≤0.5280 |
| 2 | Optical standard 2 | 0.45543–0.45749 | ≥0.4863 | ≤0.3602 |
| 4 | Optical standard 4 | 0.31896–0.32109 | ≥0.4851 | ≤0.3410 |
| 10 | Optical standard 10 | 0.47443–0.47613 | ≥0.4878 | ≤0.3588 |

The last two columns refer to the same putative lower source gap in chart energy units. Each pair comes from measurements on the same source and matched standard. Every conflicting setting and both laboratories' individual intervals are recorded in the [bare-contact summary](bare-results.json).

## Why a phase match can appear without resonant absorption

The compensated instrument applied the native turn to both endpoints at each recorded booking, then used an independently calculated inverse frame pulse. Take an incident non-cold label with probability \(p\). For a given pair of SWAP signs \(s,t=\pm1\) and one ordering of the two final labels, its probability is \(p(1+st\cos\delta)/8\). Here \(\delta\) is the difference between the donor's and receiver's recorded phase advances, including the phase plate. Summing both terminal orders with the sign product reads \(p\cos\delta\). Summing over both signs while requiring the receiver to end excited gives \(p/2\), exactly independent of detuning. These equalities also hold after mixing unfiltered donor preparations when the compensated read is used. The cold/cold records have their own bin. [Finite branch and two-path identities](ExchangeSpectroscopy.lean) · [Direct matrix checks on real, complex and mixed preparations](test_spectrometer.py)

The two stations measured **0.49889–0.50101 rungs** across 384 compensated settings. For example, at port 1 and eight round trips, station A recorded 0.38444 chart energy units in standard 1 and 0.16007 in standard 4. Both standards took half of their own rung. In a changed apparatus, each native sharp comparison was replaced by a coherent balanced exchange. A single such contact had the same two-terminal populations on each preparation. After two contacts, flipping the receiver phase at the matched spacing changed its deposit by **0.99957–1.00033 rungs** across the eight port/station pairs. The same detector can resolve an energy change of the expected size. [Complete compensated and coherent counts](counts.json.gz) · [Direct decoder](headline.py)

## Energy on the uncompensated native return

A second experiment left both registered turns in place, in both seam orientations. The receiver reads responded to the drive, ranging from 0.44529 to 0.60567 rungs across all settings. Take \(h=E_U-E_A\) from the independently weighed guide component and grant its use as the unfiltered donor's upper orbital gap. The desired lower gap is \(\ell=E_A-E_C\). For a passive source-to-store energy balance, the separately recorded changes must obey

\[
\ell\,\Delta P_{\rm donor}(A\text{ or }U)
 + h\,\Delta P_{\rm donor}(U)
 + v\,\langle k_{\rm receiver}\rangle=0 .
\]

Here the receiver started on rung zero and \(v\) is its calibrated spacing. The donor input populations came from a fresh source-only reading. The donor free word, the receiver oscillator and the intervening phase plate are diagonal in the terminal meters. Even allowing either sign and any size for \(\ell\), its necessary ranges from the matched exposures are disjoint at every source. The passive interpretation fails with independent allowances for both optical quantities. The likely missing term in this attempted balance is work exchanged by the apparatus performing and recording the driven comparison. Measuring its physical work is a distinct experiment. [Bare-contact design](BARE_DESIGN.md) · [Full registered-turn counts](bare-counts.json.gz) · [Independent conservative interval decoder](bare_headline.py) · [Earlier signed work on three dials](../balanced_work/README.md)

## What the finite chain establishes

The measured sign correlation gives a frequency difference on the same archived material that drove the receiver. Digital observations repeat under whole phase windings. The reported frequency band chooses the representative within π radians per round trip of optical standard 1 and propagates all compatible windings within that band. Earlier within-word data provide additional time resolution. An energy assignment \(H\mapsto H+F(N)\) also preserves these fixed-material-number work records for arbitrary \(F\). In particular it can change the work of creating a separated pair relative to creating one member twice. The measurements give neither the free mass shell nor the absolute creation energy of that source. No mass value in keV was used. [Recorded-time resolution](../../row_03/within_word/README.md) · [Number conservation in the native construction](../../row_03/clock_handoff/HandoffBalance.lean) · [Exact offset identity](ExchangeSpectroscopy.lean)

A closure route is to measure an independently calibrated change of the source's energy against a source-free reference, accounting for work exchanged with the complete apparatus, or to measure its free four-momentum on the same source. For OW-03 that would allow the measured rest energy to be compared to this clock through the finite rest-phase implication on its stated phase/translation premises. OW-02 also requires the localized material selected by the dynamics and an independent second result using one anchor. Charge and localization records from a different launch require an explicit same-source identification. [Rest-phase theorem](../../../../../../Lean/Geometry/InternalClockRestFrequency.lean) · [Native charged daughters and position records](../native_flight/README.md) · [OpenWave evidence rules](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md)

The compensated arm used 3,288,334,336 original starts, including its single-contact controls. The uncompensated arm used 3,254,779,904, including independent incident-source counts. Each acquisition uses 99% simultaneous bounded-count coverage over all its displayed statistics conditional on the source, apparatus and calibrated settings. Union with the older 99% optical calibration gives at least 97% joint coverage for both acquisitions and that calibration, conditional on the source model. Variation of source or apparatus is outside these counting intervals.

## Replay

From the RER repository root, the first command uses only CPython 3.10 or newer. It reads both original integer ledgers, reconstructs the comparisons and checks the pinned inputs. The remaining commands repeat the Born acquisitions on the original source and check the theorem.

~~~sh
D=model/candidate_laws/mamenas_visser/openwave/row_02/rest_clock_closure
M=model.candidate_laws.mamenas_visser.openwave.row_02.rest_clock_closure
python3 -I -B "$D/verify.py"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "$M"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "$M.bare"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q "$D"
(cd Lean && lake env lean -j1 "../$D/ExchangeSpectroscopy.lean")
(cd "$D" && LC_ALL=C shasum -a 256 -c MANIFEST.sha256)
~~~
