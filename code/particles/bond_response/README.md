# Which changes can a bond probe excite?

Change the strength of bond 8–0 by the same small fraction in two
preparations. How much does the alignment of these two cells change?

In [Stig Norland’s E232](https://github.com/StigNorland/OPH-investigations/tree/1b4acede33b34527b2a3ab08bbf78f1b4af7749d/experiments/DM/E232)
the first positive energy curvature on a nine-cell ring falls by a factor
of 7.52 when defects at 0 and 2 move to 0 and 1. Norland finds almost zero
projection of changes in bond strength onto these soft modes.
The symmetry of his preparation explains the zero exactly. The modes that
the probes can excite get **stiffer**.

| Defect sites | First positive curvature in E232 | Curvatures reached by bond probes | Alignment slope |
|---|---:|---:|---:|
| 0 and 2 | 0.00001813 | 0.21291633 twice | 0.17744152 |
| 0 and 1 | 0.00000241 | 0.26360597 and 0.26661636 | 0.14194464 |

The second column comes from [the numerical spectrum](https://github.com/StigNorland/OPH-investigations/blob/1b4acede33b34527b2a3ab08bbf78f1b4af7749d/experiments/DM/E232/results.json).
The last two columns follow from the calculation below. This is a static control
on a separate ring model. A particle or gravity interpretation would require
a source and a detector on the same law, with a measured or proved coupling.

## Probe directions

In [the ring model](https://github.com/StigNorland/OPH-investigations/blob/1b4acede33b34527b2a3ab08bbf78f1b4af7749d/archive/audit/oph-dm32-bond-probe/verify_dm32.py)
each cell has five unit vectors in four dimensions. Write them as rows of
$Q_i$ with sum $S_i$. Up to a constant the energy is

$$
 E=-\sum_i \left( J |S_i|^2/2 + \kappa\det(Q_i^T Q_i)
                   + G_i S_i\cdot S_{i+1} \right),
 \qquad J=1/10,\quad \kappa=7/20,\quad G_i=G=1/2500.
$$

A probe varies a single $G_i$. Ordinary cells have all five vectors along a
unit axis $e$. Each defect has one vector $e$ and four vectors
$c e+\sqrt{1-c^2}\,v_j$ for the vertices $v_j$ of a regular unit tetrahedron
perpendicular to $e$. The two defects have separate coordinates $c_1,c_2$.

Rotate the transverse space by any tetrahedral symmetry and undo its
permutation of the four rows at each defect. This fixes the preparation and
preserves every bond energy. An invariant tangent must vanish on each
ordinary vector and on each defect’s axial vector, since no transverse
direction is fixed by all the rotations. At a tetrahedron vertex the
rotations fixing it force the transverse variation along $v_j$. The unit
constraint and rotations between vertices leave just one common variation
of $c$ per defect.

Thus the Hessian preserves this two-dimensional space, and every bond
gradient lies in it. Each defect touches an ordinary cell. For their bond the change of
the energy gradient per unit increase of $G_i$ is $-20$ in the defect
coordinate and zero in the other. Per unit fractional change it is $-20G$.
The probes span both directions. Any eigenvector with a curvature
below the smaller of these two eigenvalues is orthogonal to every probe.

## Curvature and normalization

Here $S_i=(1+4c)e$ at a defect and
$D(c)=\det(Q_i^T Q_i)=(1+4c^2)[4(1-c^2)/3]^3$.
Let $a$ be 1 for adjacent defects and 0 for separated ones. On the symmetric
branch $c_1=c_2=c$, either partial derivative of the energy vanishes at

$$
 -4J(1+4c)-\kappa D'(c)-4G[5(2-a)+a(1+4c)]=0.
$$

The diagonal of the two-coordinate Hessian is
$h=-16J-\kappa D''(c)$ and the off-diagonal is $-16Ga$.
The sum of squared changes of the four moving vectors per unit change in
$c$ is $4/(1-c^2)$. Thus the curvatures in the same unit tangent norm as
E232 are $(1-c^2)(h\pm16Ga)/4$. These compare energy costs per squared
displacement.

## The same bond in both preparations

Vary only $G_8$ to $G(1+\epsilon)$. Cell 8 is ordinary in both
preparations. Read the alignment $B=S_8\cdot S_0=5(1+4c_1)$ along the
stationary branch with tetrahedral symmetry. Its two coordinates can vary
independently. The energy changes by $-G\epsilon B$, so the derivative of
the coordinates at zero solves the two-coordinate Hessian equation with
right side $(20G,0)$. Inverting gives

$$
 \frac{dB}{d\epsilon}(0)=\frac{400 G h}{h^2-(16Ga)^2}.
$$

The alignment responds less in the adjacent pair. A change on a bond
between two ordinary cells gives zero response on this branch, since
their alignment is fixed at 25.

Run `python3 -I -B bond_response.py`. The calculation isolates the root
in $-0.25\le c\le-0.23$ using a positive lower bound on $h-16Ga$ and
opposite endpoint signs. It bounds both curvatures and the alignment slope
by rational arithmetic on that branch. It gives no time evolution.
