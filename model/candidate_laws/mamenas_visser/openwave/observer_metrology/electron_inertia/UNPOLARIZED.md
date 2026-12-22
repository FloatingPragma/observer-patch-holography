# Inertia from two displacements on an unpolarized source

Can a station weigh the tagged source using a rail preparation that is independent of its mass and dispersion? Each station sends a plane wave with the required measured wavelength and an unbiased choice of input rail. It records the direction of one two-site displacement and the direction of another many ticks later. The two signs have zero individual mean in the ensemble. Their correlation changes with the public waiting time.

| Prepared sphere addresses, mesh 64 | Station A (MeV/$c^2$) | Station B (MeV/$c^2$) |
| --- | --- | --- |
| Fixed level 12 | 0.508029 [0.50794553, 0.50811201] | 0.508031 [0.50794736, 0.50811384] |
| Fixed level 13 | 0.504661 [0.50457805, 0.50474386] | 0.504662 [0.50457879, 0.50474460] |
| Independently reoriented | 0.510733 [0.51064905, 0.51081607] | 0.510736 [0.51065246, 0.51081949] |

The table uses simultaneous 99% counting intervals across the unpolarized experiment, with one standard uncertainty of the external input included. Both stations use their own displacement correlations on the fixed level-12 middle tag to set the single muon scale. On the independently reoriented source these readings resolve the same shortfall relative to the physical electron as the sharper displacement test on the positive band. The menu covers both mesh sizes, 11 windings and every dyadic lag up to the protocol bound. A free-guide control gave zero opposite-direction pairs. A parked guide returned two holds when both readings succeeded. [Frozen follow-up protocol](UNPOLARIZED_PROTOCOL.md) · [Calibrated outcomes](unpolarized.json) · [Complete two-sign and refusal records](unpolarized_counts.json.gz) · [Physical electron mass](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)

## What fixes the mass

Let $B=C\exp(-2iqX)C$ be the transfer between consecutive two-tick displacements of the matched tag. A recorded displacement sign measures $D=C^\dagger X C$ at its pair’s input. Each station’s input is the equally weighted mixture of the two rails. Two successful sign readings $n$ pairs apart have product mean

$$
A_n=\tfrac12 \operatorname{tr}(D B^n D B^{-n})
    =v^2+(1-v^2)\cos(4n\epsilon).
$$

In the two eigenmodes of $B$ the diagonal entries of $D$ are the opposite group velocities $v,-v$. Its off-diagonal entry has squared magnitude $1-v^2$ because $D^2=I$. The common survival factor depends only on the tag and elapsed tick count. Each acquisition retains the initial refusal, either first sign followed by refusal, and all four coincident sign pairs. The hardware propagates the actual two-component guide transfer between its two ordinary sign meters. Direct matrix multiplication and repeated squaring generate the outcomes on the unpolarized stock. The eigenmodes enter the finite explanation of the records. [Finite two-lag inverse](MotionReadout.lean) · [Pointer and propagation code](unpolarized.py) · [Guide and finite velocity inverse](README.md)

Let $u=1-A_n$, $w=1-A_{2n}$. Eliminating the unknown oscillation period gives

$$
 v^2=1-\frac{2u^2}{4u-w}.
$$

The denominator is positive on a resolved lag and vanishes when the observed sign never changes. Simultaneous bounds on the two sign correlations propagate through the displayed ratio. The finite inverse using $q$ and $|v|$ then fixes the same gap measured by the primary motion instruments. On the separately reoriented source, mesh 64, the two laboratories at $n=131,072$ pairs read $A_n=0.026691,0.026690$ and $A_{2n}=-0.540983,-0.540986$. This gives $|v|=0.44105949,0.44105815$ at the first positive winding. This polarization preparation uses a random rail and an independently measured wavelength. The charged source, spatial guide, clock and muon conversion have the same declared scope as the primary weighing.

The complete motion module’s `--check` replays the unpolarized follow-up together with the two positive-band meters.
