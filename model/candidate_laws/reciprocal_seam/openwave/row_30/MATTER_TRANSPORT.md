# Which way does the neutral stock travel?

On the regular screen, two neutral packets give identical initial load probabilities at every owner. At exposure sixteen, one packet arrives predominantly to the right of its launch strip and the other to the left. Both use the same material bonds throughout flight. The source reverses only the sign of its B-sublattice amplitude. [Strip counts and spectral reference readings](matter-transport.json) · [Propagation and receiver](matter_transport.py)

## Receiving strips

Use 48 cells per periodic direction. The receiver reads the terminal load at every owner and reports the longitudinal strip $m$ containing the single neutral stock. Set the origin at strip 24. Across all launches the observer averages $s(m)=\sin[2\pi(m-24)/48]$. This bounded comparison avoids cutting the screen at an arbitrary wrap address. The positive direction is the orientation of the booked longitudinal translation in the [spatial phase experiment](MATTER_READINGS.md).

The source phase filter prepares a coherent packet with transverse winding zero. Its nine longitudinal winding indices are 28 through 36, with amplitudes proportional to $\binom{8}{j-28}$. The phases focus the A amplitude at the origin. At each winding the B amplitude selects one of the two bands of the calibrated generator. This packet and band selection are supplied preparations. The clocked release applies the full site-space Hamiltonian to these amplitudes. An independent forecast uses the differences between adjacent band frequencies. Writing $d_j$ for the prepared two-component coefficient relative to the origin, the complex first position moment is $\sum_j d_{j+1}^\dagger d_j\exp[i(E_{j+1}-E_j)t]$. Its imaginary part predicts the signed strip reading.

| Preparation | Predicted at exposure 16 | Measured at exposure 16 |
| --- | ---: | ---: |
| Upper band | 0.76537 | 0.76487 |
| Lower band, B sign reversed | −0.76476 | −0.76564 |
| Upper band, flat transverse sector | −0.05801 | −0.06051 |
| Upper source, ordinary quiet services | 0.00057 | 0.00156 |

Each booking issues 65,536 simulated launches and retains every strip count. The simultaneous 99% half-width is 0.01542 for the twelve signed means at exposures zero, eight and sixteen, including probability digitization. The flat control uses transverse winding 24. Its packet has the same half-unit gap as the winding-zero source and a stationary load distribution at every time. Its initial signed mean is −0.05801. [Matched source and flat-band tests](test_matter_transport.py)

## Two choices of reference port

A beat between A and B cancels a common energy shift. To measure that shift, an observer splits one neutral stock between two coherent paths. In the first path the stock occupies a selected band on a 12-by-12 screen. The reference path either parks the stock at a port with all bonds closed or prepares it on the A owners of a second matched screen with windings $(4,-4)$. On this latter path the three incident amplitudes cancel at every B owner. Its frequency against the parked setting is $51/2$ in exchange units. The preparation inverses return each spatial mode to its own input port. Recombining the paths measures both signed quadratures while preserving the total load. The splitter, inverse and phase reference are supplied interferometric controls.

| Longitudinal winding at zero transverse winding | Band | Frequency against parked stock | Frequency against the active valley |
| ---: | --- | ---: | ---: |
| 6 | Lower | [24.9981, 25.0013] | [−0.5019, −0.4987] |
| 6 | Upper | [25.9984, 26.0016] | [0.4985, 0.5018] |
| 8 | Lower | [24.6325, 24.6357] | [−0.8678, −0.8646] |
| 8 | Upper | [26.3647, 26.3679] | [0.8645, 0.8677] |

The intervals are rounded outwards. Each quadrature uses 262,144 simulated copies. The initial exposure $1/16$ resolves the whole one-stock band, whose magnitude is at most 27 on these references. Clock doubling to eight resolves the winding. Hoeffding intervals on all 128 click fractions give joint coverage of at least 99%. The lower line against the parked stock decreases as the longitudinal momentum leaves the band edge. Its squared frequency therefore excludes a positive-speed mass shell on that energy reference. Against the active valley the same matter has opposite signed branches and the measured squared envelope frequency rises. The two comparisons assign precise operational meanings to the energy zero.

## Comparison with a field pulse

The first native magnetic step of a circulation on an oriented face measures the signed face coupling $C^TC$, where $C$ is the edge-by-face boundary matrix. The squared material frequency on A instead measures $XX^T/4$, where $X$ connects A owners to their three B neighbours. Pair each A cell label with its face label in the regular chart. Both matrices have one off-diagonal entry per neighbouring cell. The signs cancel in $XX^T+C^TC$, and the diagonal is $3+6=9$. The executable checks all 81 columns of a nine-period chart. For every Bloch phase the field eigenvalue is consequently $9-4\Omega^2$. The field time step $h$ converts that eigenvalue to $4\sin^2(\theta/2)/h^2$ for phase advance $\theta$ per field update. At a material cone the field has its largest response eigenvalue. The material and face clocks are calibrated separately. [Signed face acquisition](../row_29/screen_field.py) · [Material and field stencil comparison](matter_transport.py)
