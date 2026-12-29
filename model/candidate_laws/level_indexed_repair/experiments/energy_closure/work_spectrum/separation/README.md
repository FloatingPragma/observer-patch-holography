# How much work does it take to separate the packet?

**On each of two mounted sources, the first two optically detected lines leave the packet below the measured cost of separation.** Even the higher line needs at least another **0.0220** chamber work units on the original source or **0.0281** on the changed source to place 99% of its norm in the exterior detector. The comparison uses the energy of the actual frequency-selected output. A separate source-free control started with the same compact packet and work reading and reached **89.97% outside** after release. [Work and release books](books.json.gz) · [Optical output books](line-books.json.gz) · [Independent reader](read.py) · [Replay](replay.json)

## An operational separation price

**2a · Work and spatial response.** Ada and Bea use the common s and p work calibration on the measured 4,095-bin radial apparatus. The exterior detector collects the normalized spatial power in bins 512 and above, starting at radius 32 in the chamber’s length units. The separation price is the smallest increase in mean work that puts at least 99% there. Allow arbitrary phases, coherent s/p superpositions and mixtures in the two enrolled sectors. This is a finite-distance preparation cost in the common energy meter. A detector count at infinity and a calibrated laboratory battery are outside its definition.

Prepare the compact amplitude proportional to $j(64-j)^3$ at bins $1\le j<64$. It has the same work interval on all three mountings, −0.44765 to −0.44297. A reversible reflection exchanges it with a normalized triangular packet wholly within bins 512–1023. Repeating the reflection restores both the opening work words and the aperture reading. The second mounting raises the exterior potential beginning at bin 64. For the free control, remove the binding everywhere and choose one constant energy offset to match the compact input. Nothing about its aperture motion enters that calibration. [Enrolled comparison](PLAN.md) · [Acquisition and pulse](acquire.py)

| Source | Lower bound for **any** 99%-outside preparation, from compact start | Measured increase for the reversible outward preparation | Largest allowed outer fraction at the starting energy | Measured outer fraction after 64 dwells |
| --- | ---: | ---: | ---: | ---: |
| Original | 0.41691 | 0.42892–0.43827 | 12.93% | 2.921% |
| Raised exterior | 0.60824 | 0.63042–0.63976 | 8.48% | 1.121% |
| Source removed, matched starting work | — | −0.67232 to −0.66297 | — | 89.966% |

The measured outward state qualifies as separated, so its upper work reading also bounds the minimum price from above. The two source preparations have disjoint price intervals even after allowing every other admissible separated state. The common energy of the compact input alone could not establish that result.

## The finite implication

Let $P$ be the calibrated exterior aperture and let $H$ give the work reading. Use the earlier single-bin and adjacent-pair measurements in each sector to certify a lower eigenvalue bound $b$ for $H-\lambda P$. The reader subtracts the specified penalty from each measured outer diagonal, brackets the smallest eigenvalue in each sector by integer Sturm counts, propagates the measured matrix-entry errors and takes the smaller bound. It allows any real nearest-neighbour coefficients consistent with the books. The work and aperture instruments act block-diagonally on the two sectors. [Local survey, uncertainties and independent optical scan](../README.md)

For any normalized preparation, $E-\lambda p\ge b$, where $E$ is its mean work and $p$ its outer fraction. Therefore $p\ge0.99$ requires $E\ge b+0.99\lambda$. On release at mean work at most $E_0$, energy conservation confines the fraction to $p\le(E_0-b)/\lambda$ for every dwell. A change of common energy zero cancels out of both comparisons. The chosen penalty is 31/64 on the original source and 43/64 on the raised source. The reader uses a conservative rounding of the penalty and explicit bounds for the two-dwell meter and aperture converter. The theorem uses no survey of all possible escaping wave packets.

The release uses a fixed, undriven sequence of unitary Cayley steps of the same work operator. Each step conserves its mean. The separate power readings at 0, 16, 32 and 64 dwells test the actual release. The step size, chamber dwells and kinetic apparatus are supplied. Each observer dates the delivered words on its own paid receipt clock on complete Level 4 and bounded Level 202. Both independently decode the same energies and fractions. The gate reads normalized power directly; individual particle-click probabilities would require a calibrated counting instrument.

## Follow the optically detected packet

Start with the previously prepared lowest s packet and the same dipole drive. At each of the two earlier detected peaks reproduce its original transmitted-power word, then measure the normalized p output’s work and exterior fraction. The optical frequencies identify the settings for this follow-up. The work and outer power of each output are fresh readings. In the table the additional work is a **lower bound** for taking this very output to 99% exterior in the two-sector apparatus.

| Source | Transition in chamber units | Additional work required | Measured outer fraction, upper bound |
| --- | ---: | ---: | ---: |
| Original | 383/1024 | 0.09269 | 0.000009% |
| Original | 455/1024 | 0.02206 | 0.03605% |
| Raised exterior | 466/1024 | 0.20199 | 0.000009% |
| Raised exterior | 644/1024 | 0.02816 | 0.00204% |

**OW-31.** This discharges the finite separation test on the mounted line preparations. The calibrated work operator, binding source, ports, detector and controlled preparations still enter the apparatus. The reference repair supplies the paid transport and the observers’ clocks. For an ordinary source, the corresponding reading is a separation price on matched, restored equipment, together with a spectral comparison for that same preparation. A closed cycle that gives all its energy back can still have positive separation work halfway through it. [Separation and restoration at native source 389](../../../particle_identification/pair_capture_work/central_source/recurring/separation_work/README.md)

Run `python3 -IBS read.py` to check both mounting archives against the earlier local work and optical records. Run `python -IB acquire.py` in the reference environment to reacquire both new archives.
