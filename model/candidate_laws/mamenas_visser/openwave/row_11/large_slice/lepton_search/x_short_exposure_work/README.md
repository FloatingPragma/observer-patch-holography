# Short-exposure arrivals of the held X mark

The independently timed arrival read separates the two prepared kinetic guides.
Doubling exposure raised the chance of finding the original X two dressed
steps away by **15.33×** with the nearest guide and **3.917×** with the guide
that also has a direct two-step coupling. The same detector also reads all
three signed links, so it can distinguish two words with the same address.

## Held records and controls

The replay verifies 1,488 posted sign bits and 240 terminal reader bits from
the archived 10M Mamenas–Visser run. The arrival comparison uses the held
port-8 X at sweeps 1, 2 and 1000. Ordinary archived posting leaves the X at the
source with zero-link displacement on all three bookings. The prepared branch
uses the [fixed all-plus return](../x_dressed_translation/) with its existing
1/64 acceptance, the two clear stocks and the supplied divergence-free
reset. The detector keeps the original mark, its terminal port, and the
three signed link readings on the same arrival. Parking gives zero
distance-two clicks. One retained exchange gives the source and its
immediate neighbor with equal probability and zero distance-two clicks.

Each guide uses the same seven words and the
[previous stationary and quarter-phase work references](../x_kinetic_range/).
The sharp initial X has both its source address and zero links fixed. The
posted local turn sets the two exposure lengths, with separate clock-click
counts at each held booking. Two independent banks at each booking sample
the joint terminal outcomes and retain route refusals. These are simulated
count draws from the specified preparation and detector law.

## Finite implication

On this seven-word interval let \(L_1\) and \(L_2\) be the graph Laplacians
joining words one and two steps apart. In posted-gap units the supplied
guides are \(7L_1/12\) and \(7(L_1+L_2)/32\). Matrix multiplication on the
matched word chart gives a single intermediate path to either distance-two
word in the nearest guide. The guide with \(L_2\) has a nonzero direct matrix
element. The corresponding count probabilities start at fourth and second
order in exposure, respectively. [Lean](ShortExposure.lean) verifies the
path factors and the leading two-sided probability coefficients.

For the programmed exposures of one quarter and one half radian, the replay
encloses the finite probabilities with a degree-nine rational Taylor
polynomial. For a Hermitian generator of norm \(M\), the amplitude remainder
is bounded by \((|t|M)^{10}/10!\) via the real spectral decomposition and
the scalar exponential Taylor remainder along the imaginary axis. The
exact growth ratio lies in 15.32938–15.33205 for the nearest guide and
3.91687–3.91689 for the guide with direct two-step coupling. All six count
banks resolve these alternatives. The same arrival bins also reproduce the
geometry-fixed electric field increments above the original charge's
reference field.

The implication applies to these supplied kinetic guides on the prepared
held stock. A common shift in their energy multiplies the arrival amplitude
by a global phase and leaves every address, link and field count unchanged.
The native archive establishes the ordinary control and supplies the held
stock and clock. A native propagation comparison with calibrated physical
momentum and free-energy transfer remains the open electron premise.

From the repository root, replay the [receipt](receipt.json).

```sh
python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.x_short_exposure_work
cd lean
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lepton_search/x_short_exposure_work/ShortExposure.lean
```
