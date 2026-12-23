# What keeps ringing after a single legal reversal?

[Hinge](README.md) · [Integer certificate](retention.py) · [Direct comparison](THREE_REGIONS.md) · [Raw word checks](records/three_regions.json)

**Question 2a.** At Level 5 the 34 observers within four links of 0–1024 can still distinguish a changing packet signal after ten million local arrivals of complete triplets. Removing every static and alternating contribution leaves a strictly positive signal in each five-tick window. The estimate uses the sizes of the words. Their last digits can be discarded.

## The observation

Take any settled Hinge signs with positive votes. Use them once as the opening for a blank and once with the link 0–1024 reversed. The link is in the repair tree rooted at corner zero. Only that link reverses during repair, and the settled signs are identical. Both endpoints start with four writes instead of three. Run the ordinary free step without further input.

At each observer compare the incoming triplets from the two runs, matching by sending link and ordinal t since launch. Divide their difference by \(3^t\sqrt6\) and call the resulting triplet \(X_t\). The denominator uses the six one-unit launch differences. For a group of observers the norm is the square root of the sum of their squared entries. This comparison needs a paired reference and a common identification of links. The free wave does not carry out the pooling.

**Other repairs can be present.** Start with any assignment of opening signs and change the sign on 0–1024 in the paired opening. The decision to reverse a tree edge is the parity of initial wrong votes inside the subtree cut off by that edge. Every internal reversal changes two votes there, and only the edge to the parent can change one. The paired openings differ in just two initial votes, at the endpoints of the selected tree edge on the corner graph. Every other tree cut keeps those two endpoints together. Thus precisely one decision toggles, and the final signings agree. The two incident cells gain or lose one write together. Linearity gives exactly the same contrast up to overall sign, whatever other repairs occurred.

The result holds on each of the five links circling the root. A proper rotation through a multiple of one fifth of a turn about the root carries each such link to 0–1024. Midpoint subdivision respects these rotations. The rest of the tree may break this symmetry, but each root link belongs to every breadth-first tree from that root. Only this membership is used for the launch. The certificate checks all five changes for openings 321 and 881 through eight free steps.

Let \(B_r\) include cells within r links of either endpoint. The following bounds apply to the exact normalized packets across **all** settled positive-vote signs.

| Observer reading | Cells | Local triplet counts | Guaranteed lower bound |
|---|---:|---|---:|
| Squared norm of \(X_t\) in \(B_8\) | 106 | 0 through 10,000,000 | 0.055 |
| Squared norm of \(X_t\) in \(B_{12}\) | 218 | same | 0.11 |
| Norm of \(2X_t-X_{t-2}-X_{t+2}\) in \(B_4\) | 34 | 2 through 9,999,998 | 0.44 |

The last reading vanishes identically for a fixed tag or any two-tick exchange. With error at most 0.0005 on each incoming word after dividing by \(3^t\), including the blank, the norm error is at most \(0.004\sqrt{102/6}<0.017\). The signal remains resolvable. The derivative can be taken separately on each observer's record before pooling. Its result uses no information from any later run or outside the 34 cells.

This is a finite persistence theorem for a stationary packet excitation beside a five-cell corner. The geometry of the corner can act as a trap. The proof establishes neither translation into an ordinary region nor survival after a new repair, and does not assign mass, charge, spin or species. The clock is each observer's triplet count. No duration in physical units is inferred.

## Prediction from the step

Write P for repeating a scalar on the three lanes and dividing by \(\sqrt3\), S for the signed exchange across links, and \(A=3P^*SP\) for signed incoming adjacency. The normalized packet step is
\[
 U=S(2PP^*-I).
\]
P is isometric and S is orthogonal with \(S^2=-I\), so A is skew-symmetric and U is orthogonal. For any scalar profile z,
\[
 U Pz=SPz,\qquad U SPz=Pz+\tfrac23 SP A z.
\]
In particular \((U-U^{-1})P=\tfrac23 P A\). For the launch \(X_0=Pp/\sqrt2\), the filtered triplets satisfy
\[
 2X_t-X_{t-2}-X_{t+2} = U^t P(4b/9)/\sqrt2,\qquad b=-A^2p .
\]
This follows by applying \(-(U-U^{-1})^2\) to the launch. The certificate also checks the identity on actual integer steps at t = 2.

It suffices to compute on one settled signing, using the two launches \(p=e_0\pm e_{1024}\). The ratio between any two settled signings is an undirected sign per edge. Its product around every face of the cell graph is +1. Every cycle on the sphere is a sum of face boundaries modulo two. Multiplying signs along a path from cell 0 therefore defines path-independent cell signs, and the ratio on each edge is the product of the two endpoint signs. Changing coordinates by these cell signs conjugates the two steps and preserves every local norm. It turns the physical positive launch into one of the two launches above.

## An integer witness for long retention

Use the fixed signing obtained by settling opening seed 321. Put \(L=-A^2\) and construct the integer trial profile
\[
 f_0=p,\quad f_1=(L-3I)p,\quad f_{j+1}=2(L-3I)f_j-9 f_{j-1},\quad f=f_{120}.
\]
This is a polynomial filter used only to find a witness. No filtering is applied to the dynamics. Define \(g=Af,\ F=f^Tf,\ G=g^Tg,\ a=\sqrt{G/F}\), and \(u=f/\sqrt F,\ v=g/\sqrt G\). The integer checks give \(6.189<a^2<6.190\). The two vectors u,v are orthonormal, \(Au=av\), and \(Av=-au+\delta\) with \(\delta=(FAg+Gf)/(F\sqrt G)\).

Use the four columns \(Pu,Pv,SPu,SPv\). The planes \((Pu,SPv)\) and \((Pv,SPu)\) are orthogonal. Each column has norm one and the within-plane inner products are respectively \(-a/3\) and \(a/3\). Define R on their span by the two displayed U identities with the residual \(\delta\) dropped, so that R takes each plane onto the other. Substitution in these two Gram matrices shows that R is an isometry.

For a unit vector in the span the coefficient of \(SPv\) is at most \(1/\sqrt{1-a^2/9}\) in absolute value. That column alone contributes any error. The certificate checks
\[
 \|(U-R)|_{\mathrm{span}}\|^2\ \le\
 \frac{4\|FAg+Gf\|^2}{FG(9F-G)} < (3\cdot10^{-10})^2.
\]
Consequently \(k_t=R^tPu\) is a unit vector in one of the two planes and differs from \(U^tPu\) in norm by at most 0.003 for the stated window, by summing the one-step errors.

For each plane the certificate constructs its two-column matrix Q using the corresponding unnormalized integer columns. With \(C_r\) the restriction outside \(B_r\), it checks positive definiteness of
\[
 \tau_r^2 Q^TQ-(C_rQ)^T(C_rQ)
\]
by the first diagonal entry and determinant. The values \(\tau_4=0.383,\ \tau_8=0.159,\ \tau_{12}=0.061\) therefore bound \(\|C_r k_t\|\). Column scaling leaves this check unchanged.

For any launch Y, Cauchy–Schwarz on the omitted cells and orthogonality of U give
\[
 \|(U^tY)_{B_r}\|\ \ge\ \langle Pu,Y\rangle-(0.003+\tau_r)\|Y\|.
\]
The certificate checks all needed initial overlaps by squaring positive integer inequalities.

| Y | Sign in p | Initial overlap exceeds | Norm |
|---|---|---:|---:|
| \(Pp/\sqrt2\) | both | 0.397 | 1 |
| \(P(4b/9)/\sqrt2\) | + | 1.09 | \(4\sqrt{14}/9\) |
| \(P(4b/9)/\sqrt2\) | − | 1.49 | \(16/9\) |

Substitution gives every bound in the first table. A perturbed launch of the same fixed transport, at distance at most d in normalized packet norm, changes the two unfiltered local norms by at most d and the filtered norm by at most 4d. Orthogonality of U and the triangle inequality give both estimates. This sensitivity bound concerns perturbations of the launch alone.

## One release with three comparison regions

Suppose the settled signs are invariant under the proper rotation R cycling the original corners 0, 1 and 2, with the corresponding permutation of lanes. Here R denotes the screen rotation, distinct from the four-dimensional isometry in the proof. From these signs reverse only 0–1024 before settlement. The rotation sends this link to 256–5120 and then 512–2304. Only the first link needs to be available for a single reversal. The other two regions supply comparison records in this **same** run. These rotation and preparation conditions are part of the experiment.

Each observer in the first region subtracts the average of the two corresponding triplets in the rotated regions from its own triplet, aligning lanes by the rotation and counting complete triplets from launch. Divide by \(3^t\sqrt6\) as before. Denote this contrast by d. The rotation commutes with U because it carries all links, slots and signs together. Therefore the uniform three-write contribution cancels exactly at every tick. For the one-pair signal X used above,
\[
 d_t=X_t-\tfrac12(RX_t+R^2X_t).
\]
The identity uses no second physical preparation. The rotated copies need not be dynamically independent.

The three copies at launch have disjoint supports. The same holds for their filtered launches, since \(b=-A^2p\) reaches only two links from the pair. Consequently the norm of either combined launch is \(\sqrt{3/2}\) times the original norm. The two subtracted copies together have norm \(1/\sqrt2\) times the original norm. These statements survive the change of sign coordinates used in the proof. The certificate bounds the norm of u on the union of both remote two-link neighbourhoods by \(10^{-7}\). Thus both original initial overlap bounds drop by less than \(10^{-6}\), for either source sign.

For every tick through ten million the following single-release readings follow.

| Reading | Lower bound from the witness |
|---|---|
| \(\|d_t\|^2\) on \(B_8\) | \((0.397-10^{-6}-0.162\sqrt{3/2})^2>0.039\) |
| \(\|d_t\|^2\) on \(B_{12}\) | \((0.397-10^{-6}-0.064\sqrt{3/2})^2>0.101\) |
| \(\|2d_t-d_{t-2}-d_{t+2}\|\) on \(B_4\), complete windows only | \(1.09-10^{-6}-0.386(4\sqrt{21}/9)>0.303\) for +, and \(1.49-10^{-6}-0.386(16/9)\sqrt{3/2}>0.64\) for − |

In the first two rows the unit is the original six-word launch power. The total squared norm of d over all cells is 1.5. In the third row the guaranteed lower bound in packet units before the division by \(\sqrt6\) is greater than 0.74 for both signs. The same rounding bound of 0.017 after division applies to the one-run reading. This proves a changing signal in the named region. It does not prove that a detector blind to the source location selects that region on every tick.

The integer witness proves the duration without simulating ten million ticks. To repeat the checks with the repository root on the import path, run

    python -B -m model.candidate_laws.hinge.retention
