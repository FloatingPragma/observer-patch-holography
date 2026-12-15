# How much can one outside receiver reconstruct?

**Two distributions at one electric port recover all five independent three-colour comparisons.** They predict a later vacancy reading and the entropy derivative at the uniform reference. A single active GH visit can miss that derivative even with every incident electric probe. The very next unprobed visit separates the two preparations.

[Receipt](outside_words.json) · [Calculation](outside_words.py) · [Checks on all 27 input words](test_outside_words.py) · [Light during contact](contact_light.md)

## 2a · Two stops, one port

Use [the registered path I–G–H–V](return_clock.md), Level 202 radius 3000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Transfer the local GHI preparation of [the nine](nested_screen.md) to fresh copies in its own places. Start V vacant with all three internal electric readings zero. The copied input, exterior, release, readout and handoff are supplied. The archive gives the addresses and priorities. These are simulated follow-ups.

Repeat GI, GH, HV. V counts continuing writes from release, including waits. Do **no** earlier inspection. At either 9 or 12 hold the terminal charge layout. Use the [stopped electric handoff](../row_27/joined_light.md) with zero initial magnetic difference. Subtract the initial layout held with the same apparatus. P (1549354416) reads port 0 on its **first** local field write. P needs to know which trial was run. There is no shared tick spanning the two experiments.

| Vacancy at stop | I | G | H | V |
|---|---:|---:|---:|---:|
| P's change | 3/9 | 2/9 | 1/9 | 0 |
| Blank frequency at 9 | .124997 | .565585 | .154107 | .155311 |
| Blank frequency at 12 | .596487 | .094340 | .179322 | .129852 |

For the four outward links IG, GH, HV and P0 write s, s, h, p for their face incidences. With face areas A, the registered chart gives \(p^TA^{-1}s=p^TA^{-1}h=1\). Each edge from the vacancy towards V has changed by −1. The first electric response is minus the sum of those signed projections divided by nine. Absolute readout error below 1/18 in the **difference** separates the bins in this ideal sharp handoff. Keep every outcome. If there is additional detector noise, its confusion probabilities need calibration.

Take changes in the probabilities of bins 2/9 and 1/9 at 9, then 3/9, 2/9 and 1/9 at 12. Call this five-vector b. Let Z be G's [unresolved class entropy](local_ceiling.md). On this preparation the independent comparison is

\[
 \Delta Z \simeq (-13.0332,\,3.1623,\,22.9668,\,-28.7809,\,-14.9256)\cdot b .
\]

At the blank \(dS=-dZ\) for the logical register. This last equality is a derivative. For the held prediction let V go to 21 **without** the field handoff and ask only then whether it is vacant. The change in its probability must be
\[
 (7.2235,\,3.2404,\,-2.7635,\,-4.5874,\,1.1387)\cdot b
\]
to the precision of the coefficients shown. The exact inversions amplify absolute errors in b by at most 83 and 19 respectively. The [receipt](outside_words.json) gives more digits. V can also reconstruct the comparisons without a field step by reporting its vacancy rates at 6, 9, 12, 15, 18 on separate copies.

## 2b · Why this works

Order the occupied slots from I to V. At any stop the amplitude for vacancy v has the form \(M_v=\sum_p u_{vp}U_p\). Here \(U_p\) sends a word to its entries in order p. Exchange with the vacancy preserves the order. Exchange of two occupied slots permutes it. Thus the probability of v is a linear combination of the means of \(U_q^\dagger U_p\). Apart from the identity these are the three swaps GH, GI, HI and the real and imaginary parts of the cycle GH GI. Denote their means by \(x,y,z,c,t\). The calculation bounds both five by five determinants away from zero by interval arithmetic. It also checks the resulting effects as matrices on every colour input, including coincidences and off-diagonal entries.

These comparisons determine the entire triple for a common colour rotation invariant input. The operators commuting with common rotations on three colours are spanned by the six permutations, independent already on the word 123. For a general input only this invariant part is identified. From [the three-contact score](free_switch.md), with \(a=\ln2/3+\ln3/10\), \(k=3\ln3/10\),
\[
 dZ=\tfrac a2\,d(x+y+z)-\tfrac k2\,dc .
\]
Two stops are minimal for all five means with a four-bin port. A single four-bin histogram has at most three independent numbers. V's single binary question requires at least five stops. On a sweep-stationary input V needs just 6, 9, 12, 15. To see why, name the same three swap operators X, Y, W and set \(J=(XY-YX)/(2i)\). Only GH then GI touch H or I during the sweep. Their combined colour operation is \(U=(1+iY)(1+iX)/(1+i)^2\). Multiplying permutations gives \(U W U^\dagger=(3W-X+2Y-2J)/4\). Its final expectation equals the initial one of W. Stationarity thus forces \(x-2y+z+2t=0\). The [stationary trigonometric family](joined_probes.md) spans all four changes. The first three miss a direction changing Z, as the augmented determinant verifies.

## Why the eighth contact alone cannot be the area survey

After seven visits consider \(B_{vr}=\operatorname{tr}(M_v\rho M_r^\dagger)\) on G,H. The I and G probabilities are constant. From V the only route to G by 5 passes through H at 3. G waits at 6 and splits to I and G at 7. The intervening occupied swaps preserve its norm. The entire eighth contact as seen by a colour-blind electric detector therefore depends on just
\[
 B_{GG}-B_{HH},\quad\Re B_{GH},\quad\Im B_{GH}.
\]
Indeed only G and H mix. In the other two vacancy sectors GH exchanges equal charges. The colour operation there factors out. Tracing over the unobserved labels and vacancy discards cross terms between these sectors. This holds also with an independent incident field and readout coupled only to electric occupations during the visit. It excludes prior correlations of the probe with the preparation and coherent measurements of different terminal vacancies.

Use the centred cosine of order 1 and the three centred sines of orders 1, 2, 3 of the original nine-holder sweep, divided by 42 as in [the larger comparison](joined_probes.md). The signed three-column minors of the three readings above give an exact invisible direction. Choose its sign and normalize its absolute coefficient sum to one. Its coefficients are approximately (.008227, .205530, .211635, .574609). The reference's strict lower bound permits both ±1/16. The augmented determinant with dZ has magnitude above \(4\times10^{-10}\). With V's answer at 9 it exceeds \(2\times10^{-11}\).

* Along this direction \(dZ=.00697660\ldots\) nats per dial unit. Every above GH comparison stays fixed, even at the two endpoints.
* V's vacancy probability at 9 changes by +.00005031 between endpoints. At 18 it changes by −.00020536. Errors below .000025 per arm resolve the early sign.
* Any fixed area **and** volume decoder using just that eighth electric visit would assign the same values throughout this line. It fails \(dS+\eta\,dA=0\) for every finite gain if applied to this register and region. This obstruction allows nonlinear decoders. It leaves open a survey using the later observations or other rulers.

The stopped handoff gives a second control. Any common signed field pilot after holding the charges has the same difference across all preparations by linearity. The populations carry the colour information while the propagation of the pilot stays fixed. Identifying a proper boundary and testing its [required response](physical_balance.md) still need an independent comparison.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.outside_words` from the repository root.
