# Weighing a freely propagating charged lower on six receivers

On the balanced six-address track, the declared exchange generator gives **flight inertia \(m_*=1\)** in units of \(\hbar_* T_{\rm ref}/a^2\). Halving the charged exchange gain gives **\(m_*=2\)**. Here \(a\) is one booked receiver spacing, \(T_{\rm ref}\) is the inverse angular transfer rate of the neutral dimer, and \(\hbar_*\) is the action unit. The Collider replay establishes the charged word and the electric work on each crossing. The timed arrival probabilities below are calculated from those words. Independent timed arrivals for this six-address release have not been acquired. [Native comparisons](words.json) · [Calculated arrivals and seeded draws](flight.json)

## The charge and the scale

Owners 1557806150 and 1557806151 commission the strict vacancy/double comparison at the rank-49 address of `20261203-electric-seams-v1/level202-r7904`. Its manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. On this replica the two weak labels, coin and signed collar have the four native joint outcomes, each of weight 1/4. The owners read the birth, conditionally exchange the two labels, leave the neutral upper at 1557806150 and deliver the charged lower from 1557806151 to 1557806148. All four histories deliver the same complete material and electric word. The separate herald records survive the loading. [Birth column and archive provenance](../NATIVE.md) · [Fresh preparation and all branches](words.mjs)

Receiver A = 1557806148 and the opposite receiver B = 1557806884 use the two equal three-contact arms of one enrolled hexagon. The source at 1557806151 initially carries charge −3 in thirds. Three stocks at 1557806887, 1557806886 and 1557806169 each carry +1. The source feeds A through one seam. The three coloured stocks connect to B along a single line. Both arms from A to B carry −3/2. Divergence at every owner and zero circulation round the hexagon give this equal split for the prepared network. The other enrolled seams start at zero. This supplies the balanced sharp field sector. The ring comparator has 13/17 on the birth link and odd denominators on its home field. Integer current writes preserve odd denominators. With zero initial face momenta, the field updates at action 1/3 also preserve them by addition and multiplication. Those operations cannot prepare the half-integer fields of this track from that ring booking. [Registered face and source](../../../row_30/collective-wiring.json) · [Ring birth configuration](../native.json)

The observers keep all six rim load-contrast comparisons at gain eight. They park the odd exchange projector on one closing bond and book it on the five remaining bonds. They park other material bookings and face advances during flight. The c4 electric term remains active throughout, with one electric action per exchange action and full energy \(\sum E^2/36\) in the enrolled graph. The single charged label and its two vacancy contacts see the same load energy at every address. On each outward hop along either prepared arm the flux changes from −3/2 to +3/2. Both endpoints read three thirds of charge transfer and exactly zero electric work. A separately booked full circuit of the same lower restores all material labels and winds the field by +3. It gives a gradient of **1/2 per pitch** on the released path with the same c4 coefficient. [Field convention](../../../../SPEC.md#electric-seams) · [Every reciprocal crossing](words.json)

In increasing path order, the six owners are 1557806168, 1557806192, 1557806148, 1557806856, 1557806904 and 1557806884. Each location has a different joint matter/field word. Reversing any step restores the complete incoming word. A swap between two vacancies leaves that word unchanged. Consequently the six words form an exact finite closed space for the five comparisons. On signal copies, receivers read the herald at preparation and the lower's address at the end. Separate calibration copies read the sharp fields along each route. Intermediate which-way records on a signal copy would change the experiment. [Native word checks](words.mjs) · [Independent sharp-word calculation](test_flight.py)

## What the dial measures

The odd exchange comparison is \((I-S)/2\). The five native dressed swaps give the open-path graph Laplacian multiplied by \(J/2\), up to a common energy on the balanced words. The finite wave numbers are \(k_j=\pi j/6\) and the gaps above the uniform mode are \(J(1-\cos k_j)\). Dividing \(1-\cos k_j\) by any nonzero gap gives the kinetic coefficient \(m_*=1/J\) in neutral-clock units. A homogeneous infinite nearest-neighbour extension has this same zero-wave-number curvature mass for \(p=\hbar_* k/a\). The six finite modes also admit other interpolations with different curvature.

The native neutral send and return establish adjacency on each of the five bonds. One adjacent hop defines the ruler. In the neutral dimer calculation the transfer probability is \(\sin^2[t/(2T_{\rm ref})]\). A supplied local controller uses an exponential dwell of mean \(\tau\), capped at \(12\tau\), and programs the fixed exposures at \(1\) and \(2.3\) times that same scale. The test tape for the ten directional dimer settings places \(\tau/T_{\rm ref}\) between 0.99903007 and 1.00095626, within the first transfer maximum for both fixed exposures. These are supplied clock settings and simulated counters. [Clock inputs and output](flight.json)

For an uncapped exponential clock the neutral transfer probability is \(x^2/[2(1+x^2)]\), with \(x=\tau/T_{\rm ref}\). For a sharp charge launch at address index 2, the charged return probability on the same dwell distribution is

\[
P(s)=\sum_{j,l}\frac{w_j w_l}{1+s^2(\cos k_j-\cos k_l)^2},\qquad s=Jx .
\]

Here \(w_0=1/6\) and \(w_j=(2/6)\cos^2[k_j(2+1/2)]\) for \(j>0\). They are the spectral weights of the sharp launch, with all modes retained. At least one pair with distinct wave numbers has positive weight. Thus \(P\) is strictly decreasing over the entire positive gain axis. The neutral transfer probability is strictly increasing there. Together these two counts identify the charged kinetic coefficient without a guessed fringe order or a maximum charged exchange rate. The statement applies to the supplied continuous timer. A finite list of dwell settings has a separate frequency-identification problem. [Independent fixed-dwell check](aliases.py)

For \(\tau=T_{\rm ref}\), the uncapped neutral transfer probability is exactly \(1/4\). The charged return probabilities are **683913/1062880** at \(J=1\) and **2201212827/2637286925** at \(J=1/2\). An independent test obtains both fractions by solving the time-integrated density equation in rational arithmetic on the full material and field words. Capping the timer gives 0.64345099421 and 0.83465038420. The cap changes any event probability by at most \(e^{-12}\). [Independent exact calculation](test_flight.py) · [Capped and uncapped laws](flight.json)

The scale display was tested with NumPy PCG64 seed 490263. Each bank draws 67,108,864 events from the computed address and clock probabilities. The full protocol allocates a simultaneous 99% interval over at most 100 probability estimates. It returns 0.99812190–1.00187585 and 1.99553992–2.00429814. A second implementation reads just the booked addresses, terminal counts and cap flags. Its narrower allocation over the two outputs and ten neutral banks gives 0.99838449–1.00164494 and 1.99615221–2.00376812. Both intervals quantify sampling on the specified law. [Standalone display](display.py) · [Counter and failure controls](test_display.py)

An independent inversion uses the fixed-time six-owner arrival and winding tables. Their difference bounds the absolute gain by 730.347 on the printed panel and 1192.364 on the changed panel. Two dated comparisons exclude every distant gain interval within those bounds. The table for the wound field distinguishes the two signs. On the seeded tape, the resulting signed gain is 0.99916244–1.00087555 on the printed panel and 0.49964802–0.50030506 on the changed panel. The four-owner wall comparison is held out of this inversion. [Global finite-dwell proof](aliases.py) · [Independent checks](test_aliases.py)

| Comparison | Reading |
| --- | --- |
| Printed charged exchange | Calculated free-flight inertia 1 |
| Exchange gain halved on a charged-lower/vacancy pair, both orientations | Calculated free-flight inertia 2 |
| Fixed exposure, six owners | Both simulated count panels overlap the forecasts at all six addresses |
| Fixed exposure, four owners | A changed boundary and launch give compatible sampler intervals at all four addresses |
| Full six-owner circuit before release | Winding changes the predicted address law at the same dwell |

For example, at an exposure of 2.3 neutral units the printed law gives owner 1557806192 arrival probability **0.29456039697** on the balanced track and **0.36175334632** after winding. With seed 490263 the two panels draw 19,770,098 and 24,279,089 arrivals. A timed detector at that address could distinguish the predictions directly. The changed law retains the label alphabet, enrolled routing, reflection symmetry, electric write and neutral clock. [Address probabilities, draws and forecasts](flight.json)

The finite prediction applies to the source-born negative weak stock, the balanced field, parked contacts and supplied local timer. A common shift of all six energies leaves every arrival probability invariant. Identification with the laboratory electron, laboratory clock and length calibration, and a comparison sensitive to an absolute rest energy require additional evidence. [Field-trapped source](../INERTIA.md) · [Energy-shift control](test_flight.py)

## A continuous impulse on the same six addresses

Five local rotations prepare a uniform charged packet over six addresses. Phase plates advance each successive address by q. The five active bonds give work (5J/6)(1 − cos q) and immediate velocity (5J/6) sin q for every real q. The inverse slope at zero is exactly 6/(5J), including the two ends of the track. With seed 490275 the work and current decoder gives 1.19232489–1.20657806 on the printed law and 2.38791203–2.41525149 when the charged exchange is halved. Separate forward and inverse counters at the held angle test both orientations. Bidirectional sharp-stock checks calibrate the pulse magnitudes. The rotation branch and phase-plate settings are supplied. [Pulse preparation and inference](tilt.py) · [Seeded counters](tilt.json) · [Independent tests](test_tilt.py)

## Reproduction

From the repository root, use a checkout of Collider commit `1fe8ebffd533269d62452c7ec92f0a6fc13eb150` and the Python scientific dependencies.

```sh
node model/candidate_laws/reciprocal_seam/openwave/row_02/electron_weighing/free_scale/words.mjs --collider PATH_TO_COLLIDER --verify
python -m model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.free_scale.flight --verify
python -B -S model/candidate_laws/reciprocal_seam/openwave/row_02/electron_weighing/free_scale/display.py model/candidate_laws/reciprocal_seam/openwave/row_02/electron_weighing/free_scale/flight.json
python -m unittest model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.free_scale.test_flight
```

The Collider replay hashes the WebAssembly kernel, field reader and source wiring. It reconstructs the complete words, including reciprocal field and Gauss readings. The independent Python check reassembles the Hamiltonian by applying each material swap to every word and evaluates the fixed-exposure amplitudes in exact rational Taylor arithmetic with a remainder bound.
