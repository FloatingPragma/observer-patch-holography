# Measuring opposite matter-wave frequencies on the 12-port array

Two receiver banks on a 384-by-384 periodic material array resolve opposite frequency shifts relative to the same neutral reference. A transverse preparation with zero longitudinal offset gives a positive shift between 0.000079967 and 0.000080131 per material exposure. With the same translation envelope a branch reversal also changes which side of a localized source receives the stock. All 30 internal icosahedral bonds per owner and all three gateway bonds are active during flight. [Terminal records](cell-readings.json) · [Passive-cell spectrum](cell-spectrum.json)

## What is prepared?

The repeat unit contains two 12-port owners. Source address 1431127786 in the Level 202 release identifies the enrolled physical mouths 0, 2 and 8. The comparison repeats this triple on both owners. Mouths connect equal port indices to the same B cell, the B cell one step back in $m$, and the B cell one step back in $n$, respectively. The specific periodic repetition and the common free exposure are supplied. The ten-owner archive has its own reciprocal port labels and boundary. [Finite camera and native address acquisition](port_transfer.py)

A single upper weak stock on vacant ports carries one load and zero electric charge. Every hop preserves its flux word. The 24-port material block at each translation character uses the full contrast and exchange on every active bond. At $K=(256,128)$ in units of $2\pi/384$, the independently specified energy window $[40,41)$ selects the lowest doublet. Denote its common material energy by $E_*$. For an offset $(h,j)$, use the two eigenvectors of the directed mouth current $hJ_m+jJ_n$ within this **corner** doublet as source templates. The target arm receives the phase increment $(h,j)$ across its cells. The reference arm retains $K$ and the same template. The preparations use a coherent spatial envelope, a path bit and phase plates. Within a repeat unit a spanning tree of the physical bonds splits a stock into the requested 24 port amplitudes. Both arms then evolve freely with the physical bonds held open. The source calibration uses no eigenvector at the held translation setting. [Source and readout](cell_readings.py)

The receiver compares translated and held preparations on two path quadratures. It reads the two primitive translation indices from their distinct sine and cosine records. The translation comparison is a separately commissioned permutation of cells that carries every port label. On the connected board, full stock swaps along paths implement the permutation. After the free wait, undo the target's spatial phase increment. Reading the two path quadratures then gives the real and imaginary parts of the target–reference overlap, including every port and material band. A same-$K$ comparison at the longest wait gave all 33,554,432 bright X outcomes and 16,775,865 bright Y outcomes. This compares two freely evolving arms on the same exposure scale.

## Calibrations and held frequencies

On separate $K$ sources the positive longitudinal current template gives 188,999 positive, 514 negative and 33,364,919 zero directed-mouth outcomes. The nonzero current readings are $\pm1/2$. The inferred cone coefficient $s$ lies in $[0.002780320,0.002836968]$ in cell-translation and material-exposure units. This interval sets the prediction scale before reading any held frequencies.

With $a=2\pi/384$ the linear cone gives $|\delta E|=sa\sqrt{(h-j/2)^2+3j^2/4}$ to leading order. The table uses $10^{-9}$ inverse exposures. Both signs are relative to $E_*$. The intervals include finite shot uncertainty. [Independent real-space test of the held lines](test_cell_readings.py)

| Measured indices | $(h,j)$ | Predicted magnitude from $K$ current | Lower-source signed clock | Upper-source signed clock |
| --- | --- | ---: | ---: | ---: |
| 257, 128 | 1, 0 | 45,492–46,420 | −46,075 to −45,919 | 45,917–46,073 |
| 257, 130 | 1, 2 | 78,795–80,402 | −80,124 to −79,960 | 79,967–80,131 |
| 260, 130 | 4, 2 | 157,591–160,803 | −157,897 to −157,702 | 157,719–157,914 |
| 257, 126 | 1, −2 | 120,362–122,816 | −122,499 to −122,342 | 122,365–122,521 |

At $(1,2)$ the longitudinal offset $h-j/2$ vanishes. A purely longitudinal gapless forecast gives zero there. Both measured signs resolve the transverse contribution. The comparisons use one cone coefficient and one corner reference. The longitudinal effective mass on a fixed transverse channel depends on its selected transverse phase.

An isolated neutral dimer times the exposure on a supplied read calendar. Its even and odd energies are 8 and 9, so the first complete transfer occurs at $\pi$. Copy the alternating endpoint record at each booked first-transfer interval and count the alternations. The temporal banks use $1,2,4,\ldots,8192$ such intervals. An endpoint read after $\pi/2$ gave 16,782,652 transfers in 33,554,432 trials. Reads at $\pi$ and $3\pi$ both gave a transfer on every trial. A terminal parity alone therefore leaves the number of transfers ambiguous. Calendar spacing is commissioned on the replica. Dating production-sweep events in observer proper time needs a separate clock comparison.

Each held source also receives an independent coarse frequency check on fresh copies. Within $[40,41)$ the two sign windows separated at $E_*$ contain one line apiece at each held index. The spectrometer is supplied with enough resolution to distinguish the sign. Every failed check contributes to the estimated contamination of that source. The Ramsey banks retain all trials. If at most $\eta$ of the source lies outside the selected line, its complex return differs from the pure phasor by at most $2\eta$ at every wait. This bound and both measured quadrature errors give a phase interval. Intersect all allowed $2\pi$ windings successively across the fourteen waits, starting with the width-one energy window. The signed intervals in the table survive that inversion. The coarse check supplies the branch assignment. The signed frequency magnitude comes from the time series.

The instrument issues $2^{25}$ simulated trials per bank on a $2^{32}$ cumulative grid. There are 267 registered marginals: two directed-current outcomes, sixteen translation quadratures, eight coarse-window failure rates, 224 temporal quadratures, two same-arm controls, three dimer controls and twelve packet means and region fractions. Bonferroni allocation for up to 320 marginals gives simultaneous coverage of at least 99%. The current uses binomial Clopper–Pearson limits. The other bounded readings use Hoeffding limits with grid uncertainty. The resulting frequency precision belongs to the declared comparison of two arms with a common clock.

## Does a localized stock travel?

On the transverse $K$ strip, prepare the same longitudinal Gaussian Fourier envelope around index 266 in separate lower and upper $K$-current templates. Its launch distribution has standard deviation two momentum bins. Each spinor is fixed across all Fourier components. After 1,024 dimer ticks, measure the occupied column on every copy. The supplied quiet primary control preserves the starting stock. Columns use the signed cut $[-192,191]$ with the launch centre at zero. The receipt gives the complete count histogram on that cut.

| Preparation | Column below −3 | Column −3 through +3 | Column above +3 | Measured mean column |
| --- | ---: | ---: | ---: | ---: |
| Lower current template | 21,475,648 | 5,123,447 | 6,955,337 | −8.97816 |
| Upper current template | 6,950,805 | 5,123,030 | 21,480,597 | +8.98428 |
| Ordinary quiet service | 13,735,735 | 6,079,433 | 13,739,264 | +0.00131 |

The simultaneous mean uncertainty is at most 0.156 column. The current calibration gives a leading displacement magnitude of 8.94–9.13 columns at this wait. The arrival read is independent of the path interferometer and includes all 24 port components at every longitudinal momentum. It establishes freely propagating neutral matter on this periodic physical-port comparison. Its translation and exposure units require separate calibrations for laboratory distances, proper times and particle rest energies.
