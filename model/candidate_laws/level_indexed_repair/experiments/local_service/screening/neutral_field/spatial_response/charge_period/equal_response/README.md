# Can the same real source response give opposite parity readings?

Yes. One grant at 24 and one at 28 produced the same **497/2,160** reading on the calibrated source meter. On both preparations observer 7 counted no receipts from 2, reached credit 94, and the collector received one payment. A separately calibrated parity meter nevertheless read **even at 24 and odd at 28**. Observer 26 could already distinguish the two histories on its first subsequent probe payment, to 37 after the grant at 24 and to 17 after the grant at 28. The scalar measurement discards a distinction present in the shared records. [Plan](PLAN.md) · [Source-hidden probe and witness windows](windows.json.gz) · [Sealed sources and bilateral records](key.json.gz)

**2a · Observer measurement.** Every arm used the same cleared Level 0 opening, seed 6266, stock four, placement one and standard priority. Observers registered the first local issue side during a covering train of paid probes from 26. Combining these sides with 7’s source-window count gives the real response. Applying the earlier binary calibration to the same sides gives the independent parity. The reader answered all six pair comparisons before opening the source key. [Real-meter identity](../PHASE.md) · [Earlier binary calibration](../../../probe/fixed_sites/blind_meter/signed_parity.py)

| Source, revealed afterward | Real response relative to blank | Selected parity relative to blank | Probe payments per flight |
|---|---:|---|---|
| Blank | 0 | Even | 16, 20, 81 |
| One at 24 | 497/2,160 | Even | 76, 3, 63 |
| One at 28 | 497/2,160 | Odd | 88, 17 |
| One at 22 | 677/2,160 | Odd | 52, 8, 29, 69 |

**2b · Shared history.** On the positive control, funding 22 versus 28 changed the real reading by **1/12** while both parity readings stayed odd. The blind reader verified local receipt slots, and the source audit matched the working payments bilaterally and recovered one collector issue for each funded arm. The blank and 28 arms repeated the earlier native books byte for byte. [Reader](check.py) · [Six pairwise readings and complete calibration](readings.json)

**1 · Substrate.** The contact survey fixes the vector \(q=L^{-1}e_2\), so the exact real response to a source difference \(g\) is \(q^Tg\). Ten single-donor pairs have equal \(q\) and opposite readings on the particular binary calibration used here. The 24/28 trial is one of them.

There is a stronger test that permits any of the 64 earlier calibrations assigning odd parity to the four reference grants at 22, 28, 26 and 30. All 38 entries of \(6480q\) are integers with greatest common divisor one. The real responses to signed differences therefore form \((1/6480)\mathbb Z\). An additive binary function of this scalar is fixed by the value on its one generator. Its only nonzero choice is \((6480q^Tg)\bmod 2\). This proof also applies when the laboratory uses only nonnegative programs: each signed difference is the difference of two such programs. The unique nonzero choice reads **odd, odd, even, even** on the four references. Consequently none of their 64 admissible calibrations can be recovered from the scalar for every source program.

Two equal-sized source programs exhibit that failure without using large doses. Grant once each at **5 and 27**, or once each at **16 and 29**. Both programs have predicted real response 3,412/6,480. All 64 anchored parity calibrations predict opposite bits on the two preparations. The checker establishes this consequence from the measured contact coefficients and the complete calibration basis. The live comparison above used 24/28. [Calibration and exact checks](readings.json)

**What another physical meter could still do.** Moving the witnessed payment to a different payer changes the Green column. For each of the 38 possible payers the reader scaled its column to primitive integer entries and computed its parity. Payers **0, 10, 11, 32 and 33** each admit a real response whose parity meets all four reference readings. Across the roster, none gives the particular binary calibration used in the 24/28 experiment on every donor. Each alternative remains eligible for an independent test of electric coupling on separately isolatable products. These native source comparisons do not settle that premise of OW-01.

Run `python3 -B check.py --blind-only` for the source-hidden comparisons, `python3 -B check.py` for the full audit and `python3 -B acquire.py` to regenerate the native records. The reader uses SymPy for the earlier meter calibration.
