# Does the source select a moving ground multiplet?

**The finite tree has a protected dipolar triplet. Its protecting symmetry is lost on the uniform honeycomb.** In the vacancy medium the three tree ground modes occupy almost three of the six outer tips. Their energy rises from 17.860615 to a mean of 68.728378 when the outer contacts open. The uniform honeycomb has only two low modes per momentum below 52.27. At zero momentum the whole pair has zero projected vector dipole.

This comparison tests a way to select the [moving neutral packet](README.md). The ground hypothesis was suggested after the angular response was known. The material booking, charge balance, electric gain and units are the same as there. The optical drives are parked. [Integer and numerical comparisons](ground.py) · [Measured values](ground.json) · [Energy inequalities in Lean](StarTransport.lean)

## The tree and its three ground modes

Interchanging the two children of any one tip preserves the ten-owner Hamiltonian. The three interchanges commute. Exchanging two colours contributes a minus sign in the singlet. The three parities split the 840 placements into eight sectors. Integer signed orbit columns \(P\) give the restricted Hamiltonian and Gram matrix without normalizing any column. Rational symmetric elimination counts the negative pivots of \(1000P^T(18H)P-18gP^TP\), for \(g=17860,17861\).

| Negative parities | Number of sectors | Dimension each | Eigenvalues below 17.860 | Below 17.861 |
| --- | ---: | ---: | ---: | ---: |
| None | 1 | 185 | 0 | 0 |
| One | 3 | 137 | 0 | 1 each |
| Two | 3 | 73 | 0 | 0 |
| Three | 1 | 25 | 0 | 0 |

Permuting the three arms identifies the three one-odd spectra exactly. The next energy is approximately 17.862803. A one-site electric perturbation changes at most one sibling parity. Hence its projection between different one-odd sectors vanishes. In the direction of the first arm the three projected dipoles in bond units are approximately \(-1.1871122,0.5935561,0.5935561\). There is linear splitting without selecting an excited preparation on the isolated tree.

On the regular incident fields the lowest **projected** member gives positive corrected acceleration for both signs at 17 of 17 radii. At radius 256 the two readings are \(2.9361\cdot10^{-9}\) and \(2.9514\cdot10^{-9}\). These use work projected to the unperturbed triplet and an immediate material release. They are not equilibrium readings of the perturbed Hamiltonian. Some splittings exceed the gap to other modes. The unselected triplet cancels between signs. The choice of ground member is physical data. An initial equal incoherent mixture of the three levels puts at most one third of its weight on any single output line after any unitary evolution, by Bessel's inequality. Preparing the minimum of a projected energy requires an additional operation or a relaxation mechanism.

Each occupied outer tip has two outward charged exchanges with distinct electric increments. Opening them adds \(2(8+1/2)=17\) of diagonal work per occupied tip in a vacancy medium. The expected number of occupied tips is 2.9922213 in each ground member. The independent sibling permutations cease to preserve the released graph. The upper-medium tree instead has a simple ground and its vector dipole vanishes by rotational symmetry.

## A gap for other internal modes in a uniform medium

Take a homogeneous honeycomb with periodic boundaries of \(N\times N\) unit cells, \(N\ge10\), so the local neighborhoods used in the count do not wrap. Keep the vacancy medium, four charged stocks in the colour singlet, sharp integer electric strings with their specified divergence and every circulation sector. Material swaps change the strings. No incident field is applied. On a finite lattice the electric diagonal has finite sublevel sets and the material part is bounded. This gives discrete spectrum even with all integer fluxes. The following argument is uniform in \(N\). Its energy cutoff describes this material release.

Each connected support has three occupied bonds. The six boundary edges contribute 51 to its diagonal. Connected-to-connected hops between different supports do not occur in one exchange. For the internal block, use the position of the weak lower as the four coordinates. A colour-colour bond contributes 1. A weak-colour bond contributes diagonal \(1/2\) and an off-diagonal entry of magnitude \(1/2\). On the occupied tree the signs can be removed by a diagonal change of basis. Moving the lower across one internal edge updates just that string. The difference from the canonical tree dressing is therefore the same divergence-free circulation throughout the block.

* **Canonical star.** The center and normalized symmetric sum of leaves give the matrix with diagonal \(5/3,28/9\) and off-diagonal magnitude \(\sqrt3/2\) above 51. The other two eigenvalues are \(28/9\). The scalar trial vector with center 1 and equal leaves \(1/4\), in the sign-adjusted basis, costs less than 1.27 above 51. The second eigenvalue in the symmetric block is at least \(28/9\). There is exactly one low scalar per star in this compression.
* **Star with a nonzero circulation.** The weak-center string is a gradient and orthogonal to every circulation. Every nonzero divergence-free integer flow contains a cycle of length at least six. Thus the weak-center squared flux costs at least \(3+6=9\) before division by 18. For a weak leaf the three positive stocks are at distances 1, 2 and 2. Any integer flow to the sink has squared norm at least their total distance 5. In fact it decomposes into paths and cycles, and \(f_e^2\ge |f_e|\). The center and the norm of the leaf part give a lower bound by the two-dimensional form with diagonal \(2,25/9\) and off-diagonal \(-\sqrt3/2\). It exceeds 1.43 above 51.
* **Path.** The distance lower bounds on the squared flux are 6 at an end and 4 at an interior site. The two end amplitudes couple to the two interior amplitudes by a matching. The interior-interior hop lowers their diagonal by at most \(1/2\). The resulting bound in the end and interior norms has diagonal \(17/6,31/18\) and off-diagonal \(-1/2\). It exceeds 1.53 above 51.

On a unit vector orthogonal to every canonical star ground line let \(s,p,q\) be the norms of the connected star, connected path and disconnected parts. The [whole-boundary census](carrier.py) gives exactly one connected parent for each exit from a star and at most two for an exit from a path. In particular the star and path exit supports are disjoint. With \(z\) the norm of the outgoing block on the connected part,

$$
 z^2\le\tfrac32s^2+3p^2,\qquad
 \langle H\rangle\ge52.43s^2+52.53p^2+64q^2-2qz>52.27.
$$

The last step follows by completing the square in \(q\), since \(11.73\cdot0.16>1.5\) and \(11.73\cdot0.26>3\). The [Lean file](StarTransport.lean) checks these form estimates and the strict cutoff.

The canonical star ground lines give two independent trial waves at each crystal momentum, one per sublattice. Every superposition of them costs less than 52.27 because one hop does not join two different stars. Orthogonality to the two waves within that momentum sector implies orthogonality to every translated star ground line. The bounds therefore place **exactly two** eigenvectors, counted with multiplicity, below 52.27 at each momentum. Projection onto the trial space is one-to-one there. This proves a low-band count and constrains its symmetries. It does not identify the momentum minimizing the lower band or prove a dispersion relation.

## Which modes can have a linear dipole?

At zero momentum a rotation by \(120^\circ\) fixes each canonical scalar wave. It cycles the three colours by an even permutation. Projection onto that pair intertwines the rotation and is injective on the low pair. The rotation therefore fixes every vector in the low pair. A vector operator between these states has both planar components zero. A uniform electric probe of the periodic system couples to the signed sum of the oriented bond vectors times their fluxes, with a common conversion factor. This avoids a choice of position branch at the periodic seam. It is translation invariant and transforms as a vector.

At each momentum, inversion through a bond center followed by complex conjugation preserves momentum and squares to the identity. The real material generator respects it and the uniform electric dipole is odd under it. In an orthonormal basis fixed by this antiunitary symmetry, a projected Hermitian dipole is purely imaginary and antisymmetric. A simple level has zero dipole. On the two-dimensional low pair both components are proportional to the same single antisymmetric matrix. At a momentum fixed by the threefold rotation the two components must vanish, since conjugation on this real one-dimensional space has order dividing three and hence acts as the identity. This includes the honeycomb valleys when allowed by the periodicity.

At other momenta this argument allows a directional splitting at an accidental degeneracy. A linear crossing with nonzero velocity splitting cannot be a local minimum of the lower continuous band, since some infinitesimal momentum displacement lowers a branch. The bounds leave other degeneracies, changed preparations and other carriers separate. They exclude reading the tree's dipolar triplet as a protected ground multiplet of the translated uniform system.
