# From local spin records to a frequency

On a sharp triplet with zero port charge, both endpoints of ordered seam $(a,b)$ receive real rotations. Write $u,v$ for the two port vectors in the selected triplet and $s$ for the recorded contrast. The rotation vector, its principal magnitude and the ideal incoming mismatch obey

$$
\nu(s)=-\theta\left(\frac{s}{4}(u+v)+\frac{s^2}{8}u\times v\right),\quad
g(s)=\lVert\nu(s)\rVert,\qquad \Phi=\mathrm{tr}[(\rho_a-\rho_b)^2].
$$

This expression follows from $[\widehat u,\widehat v]=\widehat{u\times v}$ in the registered seam unitary. Exact incoming contrast means $s=\sqrt\Phi$. With finite SWAP banks the apparatus holds each observed $s_j$ for one booked service. The state in the calculation gives the distribution of records. The reader uses the terminal labels and the count of its own completed seam bookings. The generic proposal with nonzero $Q_p$ is outside this calculation. [Registered operator](../../candidate.py) · [Source and receiver code](measure.py)

## The detected angle

Let $J_i=i\widehat{e_i}$ for three fixed laboratory axes. Its eigenvalues are $-1,0,1$. The projectors are $(J_i^2-J_i)/2$, $I-J_i^2$, and $(J_i^2+J_i)/2$. The fourth terminal outcome covers the whole other sector. For a pure positive-polarization preparation along $e_j$, $\langle J_i\rangle=\delta_{ij}$. For any sequence of recorded turns with product $R$, each component at the single terminal meter has mean $R_{ij}$. Thus a polarized launch gives an observable spin without an initial measurement or a bypass reference. Its orientation is a supplied resource. On a fixed seam in the ideal bank limit, the mean spin follows $R^n e_j$ and the perpendicular components are sinusoids of discrete angular frequency $g$. A pure polarization along the turn axis is stationary. The finite booking records allow the axes to drift. The three-Cartesian-start read reconstructs the sense as well as the magnitude. Reversing all steps reverses the first signed turn in both runs. [Source and terminal instrument](polarized.py) · [Oriented records](polarized.json)

For the uniform triplet $I/3$, each fresh one-time spin read is uniform for any ordered service history. Write $E^a_j,F^b_i$ for the two spin projectors and $\mathcal C$ for the sequence of channels conditional on the public bookings. An initial Lüders measurement of $j$ followed by a terminal measurement of $i$ gives

$$
p(a,b\mid j,i,\text{bookings})=\tfrac13\mathrm{tr}[F_i^b\mathcal C(E_j^a)].
$$

A separate run prepares $\sum_k |k,k\rangle/\sqrt3$ on a reference and this defect. Alice keeps the reference and reads $(E_j^a)^T$ at reunion, while Bob reads $F_i^b$. Contracting the reference indices gives the identical probability, at every exposure, for any channel on the defect. Rolling SWAP banks always use fresh unselected replicas at both endpoints. Conditioning them on Alice's spin outcome would change the experiment. Independent reference and defect stocks give $1/9$ for each of the nine allowed paired outcomes and zero for the other sector. The simulated acquisition verifies the full two-time joint law against propagation of the bipartite density at each retained appointment.

Since $R J_j R^T=\sum_i R_{ij}J_i$ and $\mathrm{tr}(J_iJ_j)=2\delta_{ij}$, the signed product gives $M_{ij}=3\langle b_i a_j\rangle/2=R_{ij}$ for native turns. Direction is determined by the antisymmetric part. A local time between two adjacent appointments gives relative rotation $M_{n+1}M_n^T$. The angle inferred by the reader is the principal angle of the skew and trace parts. The control chooses the forward or inverse rotation independently with probability one half at each endpoint and each service. It has the same public two-label sector instrument, both tracial marginals and the same rolling contrast records as the native tracial control. An ideal step multiplies a transverse spin component by $\cos g$ and keeps the axial one. Its first skew moment vanishes even though transverse polarization changes. On finite bookings its moment matrices are the ordered product of the real symmetric contractions. [Recorded local rules and counts](records.json)

The program calls the native six-dimensional Kraus constructor and propagates both endpoint marginals, the complete defect-reference density and the nine unnormalized early-read branches. The independent calculation of $R$ uses the vector formula above. Rotational covariance and the ideal angles are checked on both orientations of all 30 physical seams. A planted quarter turn and its inverse test detector sensitivity. The terminal counts are seeded multinomial draws. One explicit paired outcome and the complete counts are stored for each reported appointment; the other-sector column has theoretical probability zero throughout these sharp launches. A tracial cell with no material boundary has $\Phi=0$ and no ideal turn. The finite SWAP controller gave small positive settings from clipping sampling noise, with sampled adjacent angles up to 0.01912 over the two matched-cell histories.

## Testing the material dependence independently

Let the defect be $P_1/3$ and every host port be in the opposite triplet with purity $t$. Both purities are preserved by real rotations. Their supports stay orthogonal, so every repetition has $\Phi=t+1/3$. The launch excess mismatch $C$ is the summed incident seam reading for the inserted defect minus that of the homogeneous material. There are five incident seams, with $C=5\Phi$ at release. Each held $C$ is measured on dedicated stocks, independent of the bookings and spin records. It is a static cost in mismatch units.

Both golden frames have endpoints of equal length and registered edges of length two. The coordinate identity $\lVert u-v\rVert^2=4$ is preserved by golden conjugation. Perpendicular sum and difference vectors then give $\lVert u\times v\rVert^2=\lVert u+v\rVert^2$. The two terms in $\nu$ are orthogonal. Thus

$$
g(\sqrt\Phi)^2=K\Phi(4+\Phi),\qquad K=\theta^2\lVert u+v\rVert^2/64>0 .
$$

At $t=1/3$ and $1$, the two squared angles are $28K/9$ and $64K/9$. The same ratio $g_1/g_0=4/\sqrt7$ follows in either triplet and for either seam orientation. A linear conversion of $C$ into $\hbar g$ on both materials would require a ratio of two. This exact contradiction excludes that energy dictionary on these preparations and ideal bookings. It does not identify a physical mass. [Formal scalar and edge identities](MaterialClock.lean) · [Finite coordinate and Kraus checks](test_spin_records.py)

## Finite-count uncertainty

For each of 4,096 possible signed-moment comparisons allowed by the bound, let $N=2^{23}$. Hoeffding's inequality and a union bound give a simultaneous entry error $\epsilon=\tfrac32\sqrt{2\log(2\cdot4096/0.005)/N}$. There are fewer than 4,096 measured entries. Entry errors imply $\lVert\widehat M-M\rVert_F\le d=3\epsilon$. For two native rotations the relative matrix differs by at most $D=2d+d^2$ in Frobenius norm. The trace cosine differs by at most $\sqrt3D/2$ and the length of the skew-vector sine by $D/\sqrt2$. The angle interval is therefore the measured principal angle plus or minus $\arcsin(\sqrt5 D/2)=0.018664$ radians rounded up. This bound covers the actual finite bookings, conditional on their recorded values. It does not replace the exact-bank calculation.

Each independent SWAP cost uses $B=2^{18}$ draws in each of the aa, bb and ab cohorts and the raw unbiased contrast $2(N_{aa}^++N_{bb}^+-2N_{ab}^+)/B$. The reader subtracts the five homogeneous costs from the five inserted costs before forming any interval. For each such total, the summed squared single-draw ranges are $240/B$. The four totals share a half-width $\sqrt{120\log(2\cdot4/0.005)/B}=0.058115$ rounded up. Together the cost and spin intervals have at least 99% coverage by a union bound. The material test calibrates $g_0/C_0$ on the uniform host and predicts $g_0 C_1/C_0$ on the pure host. Every interval in the table rounds outward. [Count-only decoder](measure.py)

| Simulated lab | Uniform-host turn | Pure-host turn | Pure-host prediction from linear cost |
| --- | ---: | ---: | ---: |
| 1 | [0.1523, 0.1897] | [0.2407, 0.2781] | [0.2959, 0.3883] |
| 2 | [0.1532, 0.1906] | [0.2387, 0.2761] | [0.2987, 0.3915] |

The finite result concerns a direction or a comparison reference, a known relative detector frame and a port's service receipts. The proper-time attachment, an independently measured rest energy, and a locally readable oscillation originating from unpolarized, uncorrelated stock are open clauses for the specified electron identification. The model-level frequency uses radians per completed booking. Free rotations also admit integer-turn frequency aliases if only whole bookings can be observed.
