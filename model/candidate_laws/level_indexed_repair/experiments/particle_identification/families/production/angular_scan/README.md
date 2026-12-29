# Can observers measure all three charged masses from pair counts alone?

**Yes, if they calibrate one timelike current that creates charged-lepton pairs.** Six inclusive yields at three energies and their doubles can count the open species and recover their rest masses in the same energy unit. The measurement requires neither a free-particle track nor an impulse calibration at the guide. Independently normalizing the current and measuring its invariant energy remain open on the Level 202 preparations.

### The six measurements

Use the unpolarized, transverse, pointlike electromagnetic vector-current response into unit-charge Dirac pairs. Normalize each total yield $Y(W)$ by the rate for one massless species at the same centre-of-mass energy $W$. For a lepton of rest energy $m<W/2$ its contribution is $f_W(m)=(1+2m^2/W^2)\sqrt{1-4m^2/W^2}$; it vanishes at and above the threshold mass. This is a Born-level effective description. The detector must isolate this sector, correct its full angular acceptance, bound losses and other channels, and include radiative and threshold effects in its errors. In particular, producing electron pairs with an electron beam can add a same-species exchange amplitude. The transverse-current assumption also requires checking at low incident energy. [Production formula](https://www.slac.stanford.edu/pubs/slacpubs/5000/slac-pub-5160.pdf#page=46) · [Original counting theorem and calibrations](../README.md)

At each working energy $W_j$, take an inclusive count. Repeat it at $2W_j$. If the joint error limits satisfy
$$
Y(W_j)_{\rm lo}>j-1,\qquad Y(2W_j)_{\rm hi}<(j+1)\,9\sqrt3/16,
$$
then exactly $j$ species are open at $W_j$. Every open channel contributes at most one at the first setting and at least $9\sqrt3/16$ at the second. Other channels can only add yield. Include species of identical mass separately if they are separately coupled. Apply the test in increasing windows for $j=1,2,3$. One new species must open between successive working energies. Extra species above the last cutoff remain possible.

At the first energy, invert the strictly decreasing $f_{W_1}$ on the observed interval. At the second subtract the first species' predicted contribution at **this** energy using both ends of its mass interval, then invert for the second species. Repeat for the third. One shared, unknown conversion from the energy settings to physical units cancels in every mass ratio. This does require calibrated *relative* energies at every setting, common luminosity and acceptance standards, and the observed one-at-a-time count pattern. Two simultaneous new thresholds require another measurement.

### How accurately would this resolve the observed hierarchy?

Here are six **detector targets**, calculated with published lepton masses and rounded to three decimals. They illustrate an attainable numerical tolerance for the inverse. The inversion uses only the six displayed counts and the energy settings. Treat each count as a simultaneous interval of ±0.010 in one-species units, with exact energy settings for this illustration. [PDG lepton masses, 2025 table](https://pdg.lbl.gov/2025/tables/rpp2025-sum-leptons.pdf) · [Outward rational interval calculation](thresholds.py)

| Working energy $W$ | $Y(W)$ | $Y(2W)$ | Open species inferred | Newly resolved rest energy (MeV, rounded outward) |
| ---: | ---: | ---: | ---: | ---: |
| 1.5 MeV | 0.902 | 0.995 | 1 | 0.4987–0.5220 |
| 300 MeV | 1.886 | 1.994 | 2 | 103.52–107.60 |
| 4000 MeV | 2.640 | 2.984 | 3 | 1768.12–1785.59 |

The successive mass ratios would be **198.34–215.75** and **16.43–17.25**. All three intervals are disjoint. These readings would identify the lightest mass in the calibrated lepton sector; attaching its negative-charge branch to a *particular* track would require a charge and channel tag on that track.

### What did the Level 202 detector measure?

The ring comparison used six individually calibrated catchers and three rotated, opposed source pairs. On 320 recurrent openings each rotation gave **68 aligned and 10 + 10 side coincidences**, with 232 other outcomes retained. Even allowing an arbitrary fixed directional efficiency for each coincidence detector and a separate flux for each source rotation, the angular yields miss a common spin-summed transverse vector-current prediction by **at least 16/320 in one cell**. Single releases with the first release's changes to the guide carried forward predict all 2,187 simultaneous opposed-source catches on the full menu. This measures the guide response of already funded products. A timelike pair-production yield in the units of the table remains open. [Native receipts, angular bound and efficiency controls](RING.md)

A [second finite inverse using two angular scans](ANGULAR.md) determines the three masses when they are all open at both working energies, using a fifth reading to certify the common count. Its high-energy comparison also shows why a low-energy exposure matters for the electron. A different [distant-receiver test](../../../photon/static_response/mass_support/remote_probe/README.md) measures a known change in screening; identifying its positive spectral weight with the same timelike current is a separate premise.

Run `python3 -IBS thresholds.py`, `python3 -IBS check.py` and `python3 -IBS ring.py` here to reproduce the inferred intervals, exact angular controls and native ring analysis.
