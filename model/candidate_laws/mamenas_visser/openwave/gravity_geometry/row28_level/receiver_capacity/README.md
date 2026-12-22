# Which screen can one observer read?

On the fully surveyed 81,920-cell Mamenas–Visser sphere, **at most 151 cells** could contribute independent binary polarization messages to any one receiver. This is an upper bound even with perfect relay inside each triangle and unlimited service time. A locally nonisolated cell can still belong to a small disconnected region. Counting every nonisolated cell as accessible to one observer overestimates this channel's capacity. A distributed consensus code using different physical carriers requires a separate measurement. [Contact proof](PROOF.md) · [Acquisition protocol](DESIGN.md) · [Numerical record](results.json)

| Cells | Shared gateways | Gateways with matching sector heralds | Largest allowed set | Mean allowed set at a uniformly chosen receiver |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 30 | 16 | 8 | 6.20 |
| 80 | 120 | 63 | 17 | 10.28 |
| 320 | 480 | 244 | 25 | 11.16 |
| 81,920 | 122,880 | 61,257 | 151 | 17.15 |

The decoder uses the two sector heralds and opaque contact identifiers, after the two observers' eight shared signs and reciprocal port addresses have been verified at every gateway. Permitting every edge connects all cells on all four boards. A controlled two-copy comparison changes the sign probabilities across an unlike-sector gateway while preserving endpoint symmetry and the public sign alphabet. On 65,536 simulated challenges per arm, the measured differences between the circular and real sources were +0.00203 for the native sign and +0.05785 for the changed sign. Their predictions are zero and +1/18. The simultaneous 99% half-width is 0.00715 per rate. The deepest two boards supply an additional local isolation check at 1,233 and 1,296 of 10,240 held central children respectively. Their full global component sizes were not measured. [Symmetric comparator](COMPARATOR.md) · [Native and changed simulated counts](comparator.json) · [Deep held heralds](../full_credit/results.json)

For the independently fair herald ensemble the bound also covers a receiver chosen after inspection. At level 202 the expected fraction accessible to a fixed receiver is at most $2.09\times10^{-61}$. At one binary symbol per cell, at least 54.03% of all cells must be readable even to reach the smallest area entropy in the flat posterior's central 95% interval. The probability that *any* cell has so large a component is at most $7.15\times10^{-61}$ under the specified preparation. The finite-board census needs no random-ensemble assumption. [Branching bound and assumptions](PROOF.md) · [Source bytes and survey sizes](formation-source.json)

## Does spatial curvature explain the sky discrepancy?

Both astronomical analyses use the same galaxy acoustic distances, Planck microwave spectra, and Planck and ACT microwave lensing. The screen gives $10^{122}\Lambda\ell_P^2=2.79728921$ conditional on level 202 and its physical area calibration. The original uncompressed column stream was reproduced from the four flat-model files. Four additional checksum-verified released chains allow either sign of spatial curvature while retaining a positive constant vacuum. [DESI analysis and Table 5](https://arxiv.org/html/2503.14738#S6) · [Released model definitions](https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params/README.html) · [File fingerprints](desi-source.json)

| Constant-vacuum branch | Released rows | Posterior mean ± SD | Central 95% | Level minus mean, posterior SD | Tail weight / total |
| --- | ---: | ---: | ---: | ---: | ---: |
| Flat | 59,891 | 2.96770 ± 0.03978 | [2.88997, 3.04530] | −4.2843 | 20 / 169,444 |
| Free spatial curvature | 37,441 | 2.98303 ± 0.04438 | [2.90062, 3.06326] | −4.1856 | 109 / 104,198 |

The curved chains give $10^3\Omega_K=2.321\pm1.156$ and $H_0=68.499$ km/s/Mpc, consistent with DESI's published $2.3\pm1.1$ and 68.50. Omitting the first quarter of each chain gives level offsets of −4.284 and −4.487. These offsets describe posterior distributions, and the two analyses share observations. The tails carry little chain weight. The discrepancy survives this specific relaxation of the astronomical model. [Per-chain results](results.json)

A past-light-cone observation also has a limit. Two explicitly conserved stress histories yield identical past clocks and distances while approaching different future de Sitter horizons. Using the flat posterior mean as an illustration, the extra density required today is 5.742% of that mean. Its pressure on the common past is exactly the negative of its density. A time-dependent pressure was supplied to make it dissipate later. This construction supplies neither the extra material in Mamenas–Visser nor an independently priced horizon. [Equations and discriminating measurement](PROOF.md)

## Reproduction

From this directory, `python3 -I -B check.py` recomputes the contact census, weighted posteriors, exact small graphs, comparator intervals and finite bounds offline. The curved projection is bundled here and the flat projection is in the parent directory. From the RER Lean directory run `lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row28_level/receiver_capacity/Receiver.lean`. The probability coupling on a general graph is proved in the method note. The Lean file verifies the recurrence inequalities, square inequality and stress identities used in that proof.

Using the RER Python environment, `python -B acquire_contacts.py` verifies the complete four-board USB readback, and `python -B comparator.py` regenerates the controlled local sign counts. Set `MV_ARCHIVE` for a different mount. The command `python3 -B acquire_sky.py --cache /tmp/oph-receiver-desi` downloads or verifies all eight original chains and compares their exact column projections. [OpenWave criterion and withheld physical identifications](../../../row_28/README.md)
