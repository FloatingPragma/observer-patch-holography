# Which three-dimensional action do the ports supply?

**The cell supplies a colour adjoint, not a fundamental colour triplet.** Its 13 real coordinates split into a plane for the abelian response, the three-dimensional weak adjoint, and the eight-dimensional colour adjoint. The two three-dimensional actions of the proper turns inside this array are inequivalent. This changes the interpretation of a named spatial turn in a proposed colour experiment. [Installed response and bracket identity](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L636) · [Actuator](../../../../ports.py)

## Calibrate the chart before interpreting a turn

Let $N$ contain the Cartesian coordinates of the twelve oriented vertices as rows, in executable port order. Its entries are $0,\pm1,\pm\varphi$. Let $N'$ replace $\varphi$ by $1-\varphi$. The measured chart here is the *supplied cell geometry*. The exact checker uses the integer coefficient arrays of the actuator.

| Installed coordinates | Dimension | Neighbour adjacency | Proper-turn action |
|---|---:|---:|---|
| Constant port vector and shared slot | 2 | Separate plane | Both fixed |
| Columns of $N$ | 3 | $+\sqrt5$ | Spatial triplet, weak adjoint |
| Columns of $N'$ | 3 | $-\sqrt5$ | Conjugate triplet inside the colour adjoint |
| Even under the antipodal exchange, zero port sum | 5 | $-1$ | Remaining colour responses |

For a proper spatial rotation $g$, the port permutation obeys $P_gN=Ng$ and $P_gN'=N'g'$ in this chart, where $g'$ is the same algebraic conjugation on the matrix entries. The 72° generator $R$ has trace $\varphi$, while $R'$ has trace $1-\varphi$ and rotation angle 144°. The cyclic generator $C$ is unchanged. The Cartesian and conjugate columns are mutually orthogonal. [Exact chart and block checks](check.py) · [Matrices used in the preceding witness](../witness.py)

**Why a fundamental lift would use $g'$.** Set $Y_i=D(N'e_i)$ using the first twelve coordinates. The checker verifies $[Y_x,Y_y]=\kappa Y_z$ and its cyclic counterparts with $\kappa=2-4\varphi$. The normalized generators act as cross products on $N'$. Their negative sum of squares acts by 2 on the three colour coordinates and 6 on the other five. Thus they span an $\mathfrak{so}(3)$ with zero centralizer in $\mathfrak{su}(3)$. On a hypothetical three-dimensional fundamental this $\mathfrak{so}(3)$ must act irreducibly. A reducible $2+1$ or trivial action would leave a nonzero traceless commuting matrix. In the real spin-one chart the normalized generators are the ordinary real skew matrices. A colour lift of the port turn and $g'$ conjugate them identically, so their ratio is scalar by irreducibility. Inside SU(3) that scalar is a cube root of unity. An exactly multiplicative choice on the proper-turn group $A_5$ agrees with $g'$, since $A_5$ has no nontrivial scalar character. Individual pulse paths can have central phases. Matching a physical qutrit to this chart requires an independently calibrated common frame. The remaining chart choice on its real axes is orthogonal. The conjugate fundamental agrees on the real turns.

## Two port pulses and a signed readout

Use executable ports 0 and 3, an opposite pair. Set $K=X_0+X_3-\tfrac16\sum_p X_p$ and $\omega^2=10+5\varphi$. This is a pure colour command. The matrices give $K^3=-\omega^2K$ and $-\operatorname{tr}K^2=4\omega^2$. For a simple signed test subtract two calibrated basis trials to prepare the difference $e_1-e_2$. Sum the responses at the opposite outputs 4 and 7. The reading is exactly

$$
(e_4+e_7)^T e^{tK}(e_1-e_2)=2\sin(\omega t)/\omega .
$$

Reversing the quarter pulse reverses the reading. Every proper turn gives zero because it preserves antipodal oddness. $X_0$ and $X_3$ commute, and the equal push vanishes on this probe’s whole trajectory, so the two individual port commands suffice here. For the physical centre test retain the equal-push subtraction to exclude the abelian phase. These are predictions of the supplied actuator. An ordinary payment reports a gateway. A receiver that measures the signed output on retained content is the open link. [Installed ports and contact limits](../../../../PORTS.md)

## A neutral test for a fundamental colour carrier

On a fundamental, the five-dimensional complement of the real skew generators consists of imaginary symmetric traceless matrices. $K$ commutes with rotations around the conjugated polar axis. Its two equal eigenvalues and its adjoint frequency $\omega$ give, up to conjugation and common real chart, fundamental phases proportional to $(2,-1,-1)\omega t/3$. At $t=2\pi/\omega$ the adjoint returns identically, while a fundamental acquires the scalar $\exp(\pm 2\pi i/3)$. A single-colour-sector population cannot read that scalar.

Prepare a colour-neutral fundamental–antifundamental singlet in a balanced two-arm interferometer. Let only one arm carry a closed relative transport of **one** member by the full pulse, and recombine. The predicted plus-port probability is $[1+\operatorname{Re}\operatorname{tr}(U)/3]/2$. For the colour centre it is **1/4**. Every proper real three-dimensional rotation has trace at least −1, so it gives **at least 1/3**, also under mixtures. The quadrature outputs are $(2\pm\sqrt3)/4$, interchanged on conjugation. The margin in the in-phase test is $1/12$. Match arm phases and losses, include all enrolled outcomes, and establish a physical relative holonomy with a held identity-arm and centre-neutral control. A mere change of gauge coordinates cannot actuate the interfering paths. Higher triality-carrying representations and other species-dependent phases require independent carrier identification.

Where a common colour reference can prepare and test two *like* triplets, the unique two-copy proper-turn invariant is $\Omega=\sum_i|ii\rangle/\sqrt3$. Every identical real turn on both copies preserves it. The quarter colour pulse instead gives return $|\operatorname{tr}(U^TU)/3|^2=1/9$. The full colour group need not preserve this like-triplet reference. Preparing it or reading its projector must account for the compensating colour frame. The neutral interferometer uses a singlet under the full group.

Run **python3 -IB check.py** with the reference-law NumPy environment. All matrix equalities use exact arithmetic in $\mathbb Q(\sqrt5)$.
