# What survives on the complete native sphere?

On the Level 1 sphere a neutral upper weak stock launched at owner 0, port 1 reaches owner 3 in **358,054 of 524,288** trials at exchange exposure two. Solving for 80 auxiliary scalars at each frequency and reconstructing the receiving owner's twelve port amplitudes predicts a load-arrival probability of 0.681742, with a conservative numerical error below 0.006979. Direct propagation on all 960 physical ports gives 0.681973. The same reduction predicts the spectral counts even at owners whose three physical mouths break the symmetry of the regular screen. [Complete results](port-graph.json) · [Reconstruction](port_graph.py)

## What did the archive supply?

The public Level 1 sphere has 80 owners with twelve ports each and 120 physical inter-owner gateways. The experiment keeps each owner's thirty internal bonds open. In one preparation it opens the 105 mutually enrolled gateways. Degree one occurs at three owners, degree two at 24 and degree three at 53. A second preparation opens all 120 geometric gateways, including the 15 abstentions. The material Hamiltonian is the same contrast and odd-exchange sum on each active bond in both cases. The archive fixes the wiring, service ranks and refusals. The single neutral stock, common material exposure and delayed load readings are commissioned on fresh copies. [Physical bond and clock](PORT_TRANSFER.md) · [Versioned simulation archive](../../runs/manifest.json)

The experiment uses release `20261203-electric-seams-v1`, seed 2026120113. Its public Level 1 manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Reacquisition compares the **complete** adjacency, reverse-slot, physical-mouth and primary-row objects with their public manifest hashes and the corresponding local arrays. The deposited archive also supplies the mutually enrolled graph used by the native observer journals.

## Can every owner use the regular screen's spectral map?

On the periodic screen all three active mouths at an owner have the same pairwise response. Their internal elimination leaves a matrix $aI+bJ$ in twice-energy units, where $J$ is the matrix of ones. This result extends to every closed trivalent owner graph with congruent triples. Let $T$ repeat each owner scalar on its three incident mouths and $P$ exchange the two ends of each gateway. Then $P^2=I$, $T^*T=3I$ and $T^*PT=A$, the actual owner adjacency. For $a^2\ne1$, the inverse of $aI-P$ is $(aI+P)/(a^2-1)$. The final owner equation is $[F(2E)I+A]s=0$, with $F=(a^2-1+3ab)/b$. The polynomials $P_7,Q_4$ defining $F(2E)=P_7(2E-85)/Q_4(2E-85)$ and the flat factor are derived from the twelve physical port equations. Determinant factorization restores the polynomial identity at the exceptional elimination settings. For $V$ owners and each adjacency eigenvalue $\mu$, the dispersive lines solve $P_7+\mu Q_4=0$. The ten-degree two-owner flat factor occurs $V/2$ times. Permuting the three mouths independently at every owner preserves this spectrum under the congruent-triple hypothesis. [Physical-port spectral map](cell_spectrum.py)

The native sphere fails that hypothesis. At 56 owners no pair of mouths shares an internal bond. The other 24 each have a pair joined by an internal bond. Keep the actual peer graph and reassign all its mouths to the congruent triple $(0,2,8)$ in slot order as a control. The polynomial calculation reproduces all 960 control energies within $10^{-10}$ exchange units. The first spectral threshold separates all three constructions.

| Physical-port construction | Number of levels below 40.57 | Below 41.53 | Below 42.37 |
|---|---:|---:|---:|
| All gateways, congruent replacement mouths | 0 | 160 | 320 |
| All gateways, actual mouths | 24 | 160 | 296 |
| Archived enrollment, actual mouths | 44 | 165 | 303 |

These are generator spectral counts. Each count was cross-checked by diagonalizing the full port operator. The sphere has no pair of commuting primitive screen translations supplying the two periodic winding labels in this experiment. [All eight spectral thresholds](port-graph.json) · [Cross-check of every control line](test_port_graph.py)

## A scalar transfer that retains the physical mouths

At specified complex energy $z$, solve $(H-zI)x=r$ for a source on any of the physical ports. At each owner first eliminate the ports without an active external gateway, retaining their coupling to the enclosed source. This gives a symmetric matrix $S_i(z)$ on $d_i$ active mouths and a reduced source. For three mouths write $s_{jk}$ for the off-diagonal entries. When these are nonzero, take

$$
b_i=\frac{s_{12}s_{13}}{s_{23}},\qquad
v_i=(1,s_{23}/s_{13},s_{23}/s_{12})^T.
$$

All off-diagonals of $b_i v_i v_i^T$ then agree with $S_i$. Its remaining diagonal $D_i$ can have three different entries. For two mouths one can use $b_i=s_{12}$ and $v_i=(1,1)^T$. For one mouth use $b_i=1$ and shift the diagonal by one. These are complex symmetric Schur matrices, so elimination uses transposition without conjugation. The formula requires nonsingular interior, pair and scalar pivots at the energy being evaluated. The reported counts and transfers use regular pivots.

Collect the vectors in a matrix $V$ with one column per owner and the weights in a diagonal $B$. Each inter-owner hop contributes $-1/2$ in energy units. The coupled mouth equations have matrix $L+VBV^T$, where $L=D-P/2$ is a direct sum of **two-mouth gateway blocks**. For the interior-eliminated source $r_M$, solve the 80-scalar system

$$
(B^{-1}+V^TL^{-1}V)y=V^TL^{-1}r_M.
$$

Each receiver reconstructs its mouth amplitudes as $x_M=L^{-1}(r_M-Vy)$ and back-substitutes its interior ports. The weights and the source reconstruction depend on frequency. This frequency-domain reduction retains the internal response that a single static orbital would discard. At $z=42.375+0.375i$ independent substitution passes for every one of the 960 sharp port sources on each wiring. At a real counting endpoint, symmetric block elimination gives the number of eigenvalues below it as the negative inertia of the eliminated interiors, plus the negative inertia of $L$, plus that of $-(B^{-1}+V^TL^{-1}V)$, minus that of $-B^{-1}$. These identities follow by eliminating either diagonal block in the same augmented system. [Sphere calculation](port_graph.py) · [Full port-column and spectrum tests](test_port_graph.py)

## Does the frequency-dependent calculation predict a held load?

Choose the first admitted and first abstaining pair in owner address order before calculating an arrival. Launch the neutral load from its physical mouth at the lower address. The partner accepts any of its twelve ports. Keep the two source and receiver choices fixed on both wirings.

| Launch and receiving owner | Archived enrollment | All physical gateways reopened |
|---|---:|---:|
| 0/1 to owner 3 across mouth 2 | 358,054 | 356,679 |
| 2/3 to owner 3 across mouth 0 | 0 | 357,687 |

Each bank contains 524,288 launches. On the abstaining preparation direct free propagation gives a small positive partner probability of about $7.03\times10^{-25}$. It lies below the 32-bit simulated counter resolution. The counts distinguish an admitted route from the rebooked one on the second source. The similarity of the two first-source counts cannot identify the distant appointments.

The forecast uses a frequency-domain solve to advance the freely released material. Each physical port has degree five or six, which puts the spectrum of $H$ in $[40,54]$ by the diagonal and row radii. For $K=H-47I$ approximate an exposure $t$ with $n=256$ unitary Cayley steps of length $\delta=t/n$. Each step uses the same $z=47+2i/\delta$ and the scalar reconstruction above. The difference between the exact and Cayley eigenphases over the exposure is at most $7^3t^3/(12n^2)$, from $|x-\arctan x|\le |x|^3/3$. A terminal projector therefore has probability error bounded by twice that number. The independent simulated banks evolve the full port generator directly. Their simultaneous 99% sampling radius is 0.002525 across the four banks. No fitted arrival rate enters the scalar forecast.

```sh
python -B -O -m model.candidate_laws.reciprocal_seam.openwave.row_30.port_graph --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_30.port_graph --verify-archive
```
