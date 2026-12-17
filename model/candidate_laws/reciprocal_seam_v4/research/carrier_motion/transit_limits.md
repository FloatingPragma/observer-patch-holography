# Can the first exchange give a flight distance?

**2a · Observer measurements and effective quantum fields.** Five holders compare the first terminal detection of each released mark. Their full internal exchange responses agree on two orientations of the final contact.

**2b · Emergent consensus universe.** One additional sign measured at that contact predicts the two different endpoint spans. The terminal detections do not supply the propagation time for that ruler. The result concerns these instruments only.

[Archive opening](opening.json) · [Strict birth](BIRTH.md) · [Source and control](transit_limits.json) · [Replay](transit_limits.py) · [Tests](test_transit_limits.py) · [Finite identities](TransitLimits.lean)

## A change hidden from all five marks

The source is 20261203-electric-seams-v1, Level 202 radius 3000, seed 2026120202, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. Observer 0 receives the five initial reports in consecutive versions beginning at 96 or 106. These are registration numbers. They give no duration of the follow-up.

| Guide | A | B | C | D | E | Priorities AB to DE |
| --- | --- | --- | --- | --- | --- | --- |
| Primary | 1597171498 | 1597171509 | 1597171517 | 1597171519 | 1597171516 | 22,1,2,25 |
| Control | 1597177764 | 1597177784 | 1597177736 | 1597177739 | 1597177737 | 42,40,43,44 |

Both sets of material rows show 1,2,0,1,1, with the strict BC service. The primary suffix is sealed. The control has extra exterior contacts. The simulated follow-ups hold all exterior contacts fixed with zero exterior flux and supply the [same launch](strand_response.md), colours 2,3,1 at A,D,E. The two registered schedules both repeat BC, AB together with CD, then DE. This uses the local joint generator on the restricted tree. Extending it to the whole neighbourhood would be a different comparison.

Every word determines every outward flux as the corresponding prefix charge. The diagonal electric cost and the active swaps therefore agree under the role correspondence. The script compares all 120 words and each layer. Induction on interleaved identical instruments gives the same probabilities for every joint history of these words and fluxes, including adaptive stops. Absolute addresses, port reports, numerical priorities and exterior contacts distinguish the preparations. The equivalence concerns a reader withholding those data.

The primary and control differ only on DE among the four port pairs. For the two calibrated end responses \(h=n_p\cdot n_q\), the averaged displacement has square \((1-h)/2\). Put \(a^2=(1-1/\sqrt5)/2,\ b^2=1-a^2\) with positive roots. Ports 8 and 10 give \(h=-1/\sqrt5\), ports 2 and 1 give \(h=-1\). The single bit \(h>-b^2\) distinguishes the two with margin \(a^2\). Both share \(AD=(a,3b)\). Adding \((b,0)\) or \((-a,b)\) predicts AE as 2.899463462565 or 3.402603233408 in pilot units. The independent colour bank confirms both. One bit is necessary and sufficient **within this pair**. Both banks use the supplied carrier calibration.

## How much do the clocks determine?

Each stop uses a fresh copy. The sender and receiver compare the matched release and terminal record. \(N_{ij}\) is the first stop with positive probability that j holds the mark launched at i. There is no repeated interrogation of one flight. These indices are counts in the release protocol. The [endpoint beat](strand_clock.md) is a separate calibration. Each onset has exact zero support at every preceding stop by the exchange blocks. The script encloses the positive probabilities with 160-bit ball arithmetic, rounded within \(6\,10^{-13}\). Independent dense exponentials check all 52 directed comparisons. These are calculated probabilities without a sampling claim.

On the untouched launch the table of first stops is

| From | A | B | C | D | E |
| --- | --- | --- | --- | --- | --- |
| A | – | 2 | 4 | 5 | 6 |
| D | 5 | 4 | 2 | – | 3 |
| E | 8 | 7 | 5 | 3 | – |

1. Allow stationary endpoint offsets and arbitrary positive sender scales, \(d_{ij}=r_iN_{ij}+u_i+v_j\). Weight the D minus E difference at A,B,C by \(2,-3,1\). The result must vanish. The primary pilot chords give −0.603440644287. For an additive path with equal middle lengths, weighting A minus D at B,C,E by \(1,-2,1\) gives zero geometrically and \(-3r_D\) from the stops.
2. Allow receiver scales instead. All twelve readings fit an additive path of lengths \(1,1,1,z\) for either \(z=b\) or \(1\). For \(d_{ij}=r_jN_{ij}-u_i-v_j\), take \(r=(1/2,1/2,1/2,3/4,1)\), \(u_{A,D,E}=(0,0,3/2-z)\), \(v=(-1/2,0,0,3/4,3-z)\). The signed offsets allow clock origins. This example fits onset data alone.
3. On fresh copies write the weak order at release. Either outcome gives \(N_{BA}=N_{BD}=N_{CA}=N_{CD}=2\), each with conditional probability between .249 and .251 there. Hence rates indexed by either end alone yield a vanishing rectangle \(d_{BA}-d_{BD}-d_{CA}+d_{CD}\). The positive path predicts \(-2\ell_{BC}\) and straight pilot chords predict \(2-4b\). A uniform error \(\epsilon\) in calibrated range units can hide at most \(2\epsilon\) of the middle link. The existing detections also distinguish the reverse comparison AB, AC, DB, DC at stops 2,4,4,2.

An independently clocked signal with that nonzero four-reading contrast would recover the middle range after rate calibration. This excludes a constant-speed interpretation of first exchange support under the stated corrections. Arbitrary pair delays, other propagation channels and proper-time interpretations remain open.

## Replay from reverse-engineering-reality

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m "$m.transit_limits" | cmp - "$k/transit_limits.json"
.venv/bin/python -B -m pytest -q --import-mode=importlib "$k/test_transit_limits.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/TransitLimits.lean")
```

Add `--mounted` to the first Python command to verify the manifest, five material table digests and the control row prefixes against My Passport.
