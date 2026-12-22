# An ordinary reference for regional entropy and clock work

Two observers can measure the work of slowing the contacts in a region. One measures the relative phase accumulated during a small change in contact time. The other keeps the region's records, replaces the outside material with a uniform sample of the same remaining stock and measures the energy. The second observer also records the stock correction and the contacts crossing the cut on fresh copies. On the freely released native rails the two procedures agree, including on a coherent exchange of two equally probable port readings. A local exchange of known energy sets the scale independently of the source. [Protocol](PROTOCOL.md) · [All phase, load and exchange counts](flight.json) · [Count reduction](replay.py)

## The reference that observers prepare

Use a federation of complete 12-port cells with a fixed inventory of $N$ doubles in $n$ ports. Write $n_i=1$ for an occupied port, $d_i$ for its number of actual neighbours, $P_{-,e}$ for odd swap parity on a singly occupied contact and $A=\sum_{ij}n_i n_j$. The ordinary blank-contact action is $H=24\kappa N+\sum_e P_{-,e}-8\kappa A$. Let $C=(24\kappa+6)N$, $\Omega=I/D$ in this inventory, and $g=C-\bar H$ with $\bar H=\mathrm{Tr}(\Omega H)$.

For each native contact select from one symmetric single-double marker and $8\kappa+2$ markers for both ends occupied. Include $6-d_i$ private markers for an occupied port at $i$. Select a marker uniformly and record its pass or failure on uniform sharp preparations. On a contact the symmetric and antisymmetric single-double projectors sum to its unequal-load projector. Counting the ends incident to each port gives

\[
 CI-H=\sum_e[P_{+,e}+(8\kappa+2)n_i n_j]+\sum_i(6-d_i)n_i .
\]

The accepted ensemble is therefore $R_1=(C-H)/(Dg)$. A registered coin prepares $R_s=(1-s)\Omega+sR_1$. Every $R_s$ is stationary under the actual free evolution because it is a function of that same generator. This is an apparatus choice. For the facing pair at launch the native dense publication itself gives zero ordinary parity splitting and zero reversed-source entropy tangent. The unmodified sparse publication also gives zero ordinary parity splitting, although its entropy tangent on the same contrast is $+0.0402260$ nats with the facing mounting. These checks distinguish the source of a correlation from an energy-calibrated reference for reading it. [Exact paths, failures and simulated source readouts](reference.json)

## What the entropy derivative measures

On an arbitrary region $U$, fix the inside count $k$. The normalized exterior trace $\mathcal E_U$ completes the outside uniformly with $b=N-k$ doubles. The unmarked marginal $\Omega_U$ is scalar in that block, so it commutes with the marked marginal. Set $K_{U,s}=-\log R_{U,s}$, $\beta=s/g$. The ordinary likelihood ratio obeys the exact operator identity

\[
 e^{-(K_{U,s}-K_{U,0})}=I-\beta(\mathcal E_U H-\bar H).
\]

The first law of entropy gives the derivative along an enrolled source change $\delta\rho_U$ as $\mathrm{Tr}(\delta\rho_U K_{U,s})$. Varying the reference at zero strength makes the derivative of that score $\mathrm{Tr}(\delta\rho_U\mathcal E_U H)$. Equal-degree ordinary neighbours independently set $\beta$ from the symmetric-minus-antisymmetric likelihood ratio, whose energy gap is one. This is a derivative with respect to two separately controlled preparations. At finite strength the likelihood ratio recovers exactly the same energy. The raw logarithm retains its nonlinear and finite-stock terms. On 80 owners its reversed-minus-dense source tangent is −0.034574, −0.012019, +0.025495 and +0.085987 nats at strengths 0, 1/16, 1/4 and 1. At the strongest setting the ordinary likelihood gain is exactly 274/1947 per exchange unit. On separated ports both reference single outcomes have the same likelihood. At launch a number read and a fair public bit realize that degenerate comparison. [Native marker enumeration and entropy secants](reference.py)

For $M=n-|U|$, let $c_i$ count crossing contacts at inside port $i$, $L$ be the number of exterior edges and $J=8\kappa+1$. Conditional on the inside read, the exterior stock contributes

\[
 R_U=24\kappa b+\frac{b}{2M}\sum_{i\notin U}d_i
 -J\left[\frac bM\sum_{i\in U}c_i n_i+\frac{b(b-1)L}{M(M-1)}\right].
\]

An exterior term with insufficient ports is zero. The remaining inside energy includes the full diagonal degree term at its occupied ports. Let $i,o$ count the occupied inner and outer ends of crossing edges with multiplicity, and $z$ count crossings with both ends occupied. Sharing each crossing contact's delay equally yields the exact action

\[
 E_U=\mathcal E_U H-R_U+B_\partial,\qquad
 B_\partial=2\kappa o-(2\kappa+\tfrac12)i-4\kappa z
              +\tfrac12\sum_{e\in\partial U}P_{-,e}.
\]

This operator identity holds for coherent preparations, any release time and every cut of the fixed inventory. The contact action adds on disjoint regions because each end's time variation adds. The term (R_U) corrects for the outside material that the second observer actually replaced. The crossing parity read retains phase information the endpoint counts alone miss.

## Simulated readings

The apparatus uses the native 99-dimensional pulse, a half exchange with a separately timed arm to prepare either parity, and full swaps to deliver the arm. The two dark-port delays resolve the two ordinary work lines. At zero mismatch cost a single delay suffices. Gate probabilities are evaluated from the native evolution. Recorded pointer totals are seeded binomial or multinomial simulation draws from those probabilities. The elementary marker paths and their probabilities are also enumerated exactly. The comparison enrolls all outcomes, with $2^{20}$ source launches per regional parity bank and $2^{48}$ trials per flight meter. Those sample sizes describe simulated banks. [Physical pulse sequence and sampling](flight.py) · [Independent replay and uncertainty](analysis.json)

| Owners and free mismatch cost | Region, time and preparation comparisons | Positive-gap coherent seam, odd minus even | Separated control |
| --- | ---: | ---: | ---: |
| 80, cost 8 | 372 | 1.00093 ± 0.03780 | −0.00021 ± 0.03780 |
| 20, cost 8 | 300 | 1.00035 ± 0.00945 | −0.00012 ± 0.00945 |
| 80, cost 0 | 372 | 1.00001 ± 0.00115 | +0.00002 ± 0.00115 |

All 1,044 independent-meter comparisons agree within their simultaneous 99% bounds. On the 80-owner source seam at launch, the exact measured-reference prediction is $65(51/1024)=3.2373046875$ exchange units for the reversed mounting. The independent phase meter gives $3.237311\pm0.000070$. Using the changed free cost gives $0.049805\pm0.000003$. Among the 45 region-time comparisons on the 80-owner cost-eight board, dropping the exterior correction excludes nine held source contrasts, dropping the crossing contribution excludes nine, and dropping both excludes twelve. The interferometer measures response to an imposed local change in contact time. To infer gravity, physical clocks and trajectories must reconstruct the proper-ball geometry to which that source couples.

## How much extra mass could the finite logarithm supply?

Set $y=H-\bar H$. A candidate mass observable is the whole-stock score $\bar H+F_s(y)$, where $F_s(y)=-(g/s)\log(1-sy/g)$ and $F_0(y)=y$. Calibrate its differential unit with the ordinary likelihood gap above. At cost eight all strengths $0\le s\le1$, all spatial placements and coherent mixtures on the enrolled inventory have total mass at most **2.8 times** the independently fair, disjoint two-rail ordinary mass, for either an ordinary logarithmic baseline or a logarithmic increment added to its ordinary linear baseline. The comparison counts each conserved contribution once at the ordinary gravitational coupling.

For a single cell, the sum of the squared amplitude sums on its 20 triangular faces is $5\lVert v\rVert^2+2\langle v,A_{\rm cell}v\rangle\ge0$, since each edge belongs to two faces. The one-double exchange energy on the cell is at most $15/4$. The external matching adds at most one. In the $N$-double sector, compress the sum of these single-particle Laplacians to distinct occupied positions. An occupied pair has both hops blocked and subtracts one diagonal unit. Thus $K_N\le19N/4$. Enumeration of every one of the 4,096 cell masks gives at most three independent occupied ports and at least $N-n/4$ occupied contacts. For the latter inequality, removing one occupied end from each occupied contact leaves an independent set. The bound also holds on coherent preparations by diagonal order. [Finite incidence and mask checks](lensing.py)

With $x=N/n\le1/2$, $C-H\ge Nh$ for $h=5/4+64\max(0,1-1/(4x))$. The uniform inventory gives $g/N=27/8+(1365/8)(N-1)/(n-1)\le u=27/8+(1365/8)x$. Concavity of the logarithm and its tangent give $y\le F_s(y)\le F_1(y)$. Hence the greatest calibrated energy is bounded by $N[198+u(\log(u/h)-1)]$, using $u\ge g/N\ge h$. The ordinary fair-digit calibration gives at least $455N/4$. On each of 2,048 intervals of width $1/4096$, use the left endpoint for $h$, the right endpoint for $u$. The rational 20th-order exponential partial sum at $1+[(14/5)(455/4)-198]/u$ exceeds $u/h$ in every interval. This proves the uniform $14/5$ ceiling without numerical eigenvalues, rounded logarithms or a fitted source profile. [Arithmetic certificate and both comparisons](lens_bound.json)

At 291.07 kpc the four isolated lens stacks require total mass at least 2.62, 2.54, 3.23 and 2.29 times **this enlarged ceiling**, in ascending baryonic mass bins. The comparison doubles the binned baryon upper limits, lowers the inferred lensing acceleration by two statistical errors plus the systematic allowance, and uses the isolated static pressure allowance $1001/999$. The simultaneous four-bin normal-error convention gives 2.15, 2.25, 3.10 and 2.24. These data have previously been examined. A gravitational interpretation with another native source, counting law or evolving geometry must supply its own ordinary calibration and observational predictions. [Mistele et al., Table 1](https://doi.org/10.3847/2041-8213/ad54b0) · [Pressure and exterior-bound derivation](../material_flow/README.md)

## Reproduce

From the RER root, with its numerical dependencies installed, run the following. The two reductions use the Python standard library. The lens reduction accepts `--table PATH` to check the original published table against the recorded checksum and row.

```sh
pkg=model.candidate_laws.interval_echo_published_records.spherical_dust.source_population.coverage.release.regional_reference
export PYTHONPATH=code:. OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python -m "$pkg.reference"
python -m "$pkg.flight"
python -m "$pkg.replay"
python -m "$pkg.lensing"
```
