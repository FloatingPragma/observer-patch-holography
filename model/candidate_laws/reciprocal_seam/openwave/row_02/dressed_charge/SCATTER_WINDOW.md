# Can a finite receiver check the recoil calculation?

**The shared band energy is 0.041517 to 0.041772 in neutral exchange units.** Four local phase comparisons give this intersection on simulated copies of the 66-site tree. An independently held launch from 5017 and 5010 tests whether the two stocks actually interact as the measured return requires. Every setting passes at unit gain and fails when the occupied contact alone has half gain.

The interval uses the [two-channel recoil relation](SCATTER.md) at unit exchange. It measures the offset of one branch from the band centre. The experiment does not identify a free electron. The formula for a linearly dispersing probe reflected from a relativistic target gives **incompatible** estimates on the same records.

[Finite meter](scatter_window.py) · [Independent tensor product and phase tests](test_scatter_window.py) · [Measured supports](NATIVE_ARM.md)

## Two partners on one guide

Use the [Level 4 preparation](native_arm.py) for the vacancy experiment on `20261203-electric-seams-v1`, seed 2026120113. Run manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Align both sharp orders of the strict 2661–2663 service to put the lower at 2663. Exchange the upper in custody at 2682 back onto 2661. Thus the original pair occupies the first two seats. Keep the second upper at 2685. On each sharp word a swap with a vacancy or with the other member pays the measured change in the link field. On the tree the signed cuts depend only on the lower seat. Check both directions of all exchanges, every squared total, and the 4,290 ordered pairs of distinct seats.

Observer 2661 counts continuing comparisons, with matching counts at the receivers. Use the simultaneous [release apparatus](RELEASE.md) for a third of a neutral unit per comparison. Each contact contributes half the identity minus half its dressed exchange. The diagonal adds the change in squared readings from the lower at seat zero divided by 36. A parked reference at that seat with exchanges disabled fixes this phase. This requires supplied branch-dependent shutters. The neutral partner adds no electric cost. Both ends of the path are present.

Use supplied coherent controls to prepare normalized sums of sharp words by controlled routes and undo the route labels, compensating the electric phases of those routes. A second control branch supplies a chosen output word or normalized sum at the reference cost. The two quadratures of its overlap with the released input are sign means. Keep orthogonal outcomes in the normalization. These are replica instruments. No archived event supplies their phases.

## Find a possible return without the charging reading

For lower and upper seats $l,u$, let $d=u-l$ and let $a$ be the parity of $l$. At each listed $r$ use the input columns $e^{irl}$ on fixed $(d,a)$ with $1\le |d|\le30$. After one record measure each output at $l=32,33$ and $1\le |d|\le20$. Restore the column norms and remove the output phase $e^{irl}$. The resulting matrix has 80 rows and 120 columns.

1. At each outer separation $\pm20$, sum the inputs with relative phase $e^{ip(d_\text{in}-d_\text{out})}$ over shifts from $-10$ to $10$. Average the two sides. This gives a two by two transfer matrix $W(p)$.
2. Take the normalized even return at $p=\pi/2+r$ as phase $z$. Scan for zero eigenvalues of the Hermitian imaginary part of $\bar zW(p)$. A phase derivative gives the direction of relative travel. The scan is numerical. The [root count](SCATTER.md#available-channels) independently gives the complete number on the ideal interior.
3. Fit the full measured one-step matrix to return its input times $z$. Allow both entries at every $1\le |d|\le16$ to vary freely. Beyond them include the unit incoming wave on the left and the measured outgoing directions on their respective sides. Solve by least squares. The near-contact entries have no imposed scattering coefficients. The square of each outgoing coefficient times the absolute relative velocity, divided by $\cos r$, estimates its flux. Repeating at 12 and 18 tests sensitivity to truncation.

| $r$ | Neutral reversal estimate | Range over three fitting depths | Band energy from fresh signs | Linear probe estimate |
| ---: | ---: | ---: | ---: | ---: |
| 1/18 | 0.53941 | 0.53937–0.53953 | 0.041395–0.042001 | 0.041447–0.042053 |
| 1/4 | 0.57557 | 0.57542–0.57557 | 0.041472–0.041844 | 0.042235–0.042613 |
| 1/2 | 0.62017 | 0.62007–0.62225 | 0.041517–0.041847 | 0.044472–0.044823 |
| 1 | 0.50649 | 0.50646–0.50652 | 0.041508–0.041772 | 0.054699–0.055042 |

The flux estimates use an outgoing continuation beyond the measured window. The depth ranges are sensitivities. The independent intervals below apply to the **phase crossing** and the **held launch**. Changing the contact leaves the separated phase nearly unchanged while the reconstructed neutral reversal at $r=1/2$ moves from about 0.62 to 0.94.

## Certify the bearing on fresh copies

For each measured negative bearing take two fresh settings $p$ displaced by $\pm0.00008$. Also repeat the incoming setting. Prepare each parity column of $e^{irl+ipd}$ on $|l-32|+|u-12|\le12$ and compare with $(32,12)$ and $(33,13)$. Remove the carrier at each output. Each column's normalization factor is below 13.

At either receiver at least eleven hops are needed to see the omitted input, an end or the occupied contact. For the first ten hops the compressed and extended interior propagations agree term by term. In the interaction picture of the diagonal the absolute off-diagonal row sum is at most two. The two tails in a single comparison therefore sum to at most
$$
2e^{2/3}(2/3)^{11}/11! < 10^{-8}.
$$
This bounds the difference from the periodic interior for each entry. The full infinite plane is only a way to calculate this local comparison.

With $n$ signs put $\epsilon_n=\sqrt{2\log(224/0.01)/n}$. The fresh panels have 112 real means in all. Conditional on the entire scan, Hoeffding and a union bound give simultaneous coverage of at least 99%. For $n=2^{48}$ each complex entry has error at most $b=13\sqrt2\epsilon_n+10^{-8}$. The incoming even entry on the ideal interior is a unit phase. Multiplying its measured conjugate into a measured two by two matrix costs at most $3b+2b^2$ in operator norm by the triangle inequality. Taking the Hermitian imaginary part cannot increase that error. At each pair of endpoints the eigenvalues clear this allowance, and the number of negative eigenvalues changes by one. Continuity gives a crossing. The energy range of the two-stock operator spans less than 5 neutral units, so a phase difference of $\pi$ in one comparison is excluded.

Use $p=-\pi/2-s$ and $D=1/\sin s-1/\sin r$. The [recoil identity](SCATTER.md) gives $(1+\cos(r+s))/D$. Use opposite interval endpoints of numerator and denominator. The linear comparison gives $2/D$. The calibration assumes the two neutral and charged unit gains and the tested periodic dispersion. The estimate does not require the value of the charged band gap as input.

## Hold back a new launch

Normalize the fitted wave $f$ on the finite path, with zero outside the input window. Freeze it as a detector. Start at just $(32,30)$, the lower at 5017 and the upper at 5010. After twelve comparisons test the forecast $z^{12}\overline{f(32,30)}$ for the complex overlap. This forecast would be exact for a stationary finite wave. It can fail from contact dynamics, incomplete outgoing support or reflection at the actual ends. Use $2^{32}$ trials per sign. The measured discrepancies are below 0.000042 with count radius 0.000097. With half gain on the occupied bond they exceed 0.00358. All other gains, the clock, the preparation and the detector stay fixed.

This check concerns one detector overlap. Propagating the entire fitted input on the finite path gives $\|U^{12}f-z^{12}f\|$ of 0.479, 0.513, 0.515 and 0.559. The fitted wave fails a global stationarity test.

The scan uses $2^{44}$ simulated signs per quadrature, over $10^{18}$ trials in total, generated as binomial counts. This cost and the ideal coherent apparatus limit the measurement. Run the [replay](README.md#reproduction) with `--counts` on this module to include the full scan. In each quadrature, rows are ordered by separation then lower seat, columns by separation then parity, skipping zero. The reported intervals cover counting noise under the stated instruments. They do not cover a change to the law, pulse systematics or a physical clock conversion.
