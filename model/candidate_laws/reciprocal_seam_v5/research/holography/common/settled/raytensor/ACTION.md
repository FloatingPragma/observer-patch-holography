# Which source makes this an Einstein response?

**Claim.** There is an exact calibrated **linearized** Einstein implication for the [paired angular instrument](README.md). The same signed action variation supplies the source and the equilibrium comparison. The result is pointwise at the common origin under ten comparisons. On an open spacelike region it requires the specified extension hypotheses below. Neither result supplies a universal field equation from the seam rule alone.

[Finite unit conversion](Units.lean) · [Angular decoder](Ray.lean) · [Exposure](../scatter/Modular.lean) · [OPH tensor bound](../scopes/Window.lean) · [Area and entropy](APERTURE.md) · [Verification](../scopes/verify.py)

## The independent inputs

**2a · Action.** Use the [same registration, active contrast and stationary weights](README.md#2a--who-compares-what). Write $s=\sqrt{1-|v|^2}$, $k=\pi/4$ and $F=F_b(v)=|b|^2/6-(b\cdot v)^2$. Everything below is per unit gain-corrected intervention. On setting $i$ the two active alternatives each acquire probability derivative $w_i F_i/2$, while blank loses $w_i F_i$. Their [verified complementary generator](../scatter/ECHO.md) has prices $2k,2k,0$ after subtracting the common electric offset. This gives
$$
 \delta W_i=2k w_iF_i .
$$
It concerns the two exposures on the selected code. The earlier transport, pilot bank, preparation failures, controller and reset are separate. Treating the selected variation as the full local gravitational source requires either accounting for them or showing that their remaining variation cancels. The selected action can change sign between locations. The full mean change is zero.

**2b · Geometry.** Assume the [common calibrated background](../scopes/OVERLAP.md) has radius $a>0$, dimensionless volume element $dV$ on the round unit slice and vanishing background extrinsic curvature there. The cosmological term is held fixed at $\Lambda=3/a^2$. Let $J_n$ be the first variation of $(G+\Lambda g)_{nn}$ in proper orthonormal units. For a spatial logarithmic scale variation $h$ the Gauss equation gives
$$
 a^2 J_n=-2(\Delta_{S^3}+3)h .
$$
Indeed the conformal scalar variation in three dimensions is $-4\Delta h-12h$ and the extrinsic terms are quadratic about zero. An arbitrary lapse perturbation supplies no missing spatial curvature on this slice. This is a geometric identity independent of a matter equation.

The [post-launch comparison](README.md) gives $h_{\rm raw}=(4/27)\,4sF/(3\pi)$. Correct the known attenuation before taking $h$. The homogeneous extension of $s F$ is $s[(|b|^2/6)(s^2+|v|^2)-(b\cdot v)^2]$. Its Euclidean Laplacian vanishes, so the spherical eigenvalue is $-15$. Thus $a^2J_n=24h$. The [Lean proof](Units.lean) uses this ruler identity as a hypothesis. A common proper geometry using this ruler is a physical identification. The raw comparison against the same full action predicts only $4/27$ of the corrected response.

## A minimal equality in observer units

Use natural units and $Z=\pi^2/4$. The stationary measure and a central duration in the proposed dictionary are
$$
 d\pi_*=\frac{s^2}{Z}dV,\qquad
 \Delta=2\pi a\,\frac{2k}{\ln2},\qquad G_N\ln 2=2\pi a^2 .
$$
The lapse assignment for this interval is $s\Delta$. The [modular step](../scatter/Modular.lean) gives the factor $2k/\ln2$ on the selected alternatives. Its proper-time conversion and the area unit have to be supplied or independently measured.

The **source hypothesis** is that the observer's change of local normal density $\delta\rho_n$ gives this same delivered action,
$$
 \delta\rho_n\,a^3 \frac{Z w_i}{s_i^2}\,(s_i\Delta)=2k w_i F_i.
$$
The coefficient $a^3 Z w_i/s_i^2$ is a quadrature weight for integrating a sampled density. It is not the volume of a physical cell. For instance the sum over this panel is only about $0.591\pi^2 a^3$ whereas the full round hemisphere has volume $\pi^2a^3$. There is no assertion that a point reading is the average over a finite neighbourhood. One must establish a smooth density law or a refinement before using that interpretation.

Under these independent hypotheses,
$$
 \delta\rho_n=\frac{\ln2}{3\pi^3 a^4}(6sF),\qquad
 8\pi G_N\,\delta\rho_n=\frac{16}{3\pi a^2}(6sF)=J_n.
$$
This uses the action of both banks. One bank's mean action would halve the source. The equations `RayUnits.density` and `RayUnits.normal` verify the conversion and `RayUnits.attenuation` checks the uncorrected case.

At the common event $s=1$, $v=0$, the ten $6F_i=|b_i|^2$ give a basis of normal comparisons. If the activation measurements are contractions of one symmetric stress variation and the calibrated ruler measurements are contractions of one symmetric geometric variation on matched events, `RayUnits.origin` and [the OPH decoder](../scopes/Window.lean) yield all ten components
$$
 \delta(G+\Lambda g)=8\pi G_N\,\delta T .
$$
If instead the ten normal residuals are bounded by $\varepsilon$, the maximum absolute component residual is at most $41\varepsilon/9$. This is a deterministic propagation bound. It does not bound undefined calibration errors. It avoids any need to resolve a microscopic deflection directly.

**Extension.** For the full ideal profile the signed action fixes the tangential normal block $6sF$ on each through-origin spatial slice. [Conservation and boundedness](REGION.md) uniquely continue it on the spacelike region swept out by an open family of such normals along each ray. The conformal representative there gives the same tensor independently. This statement needs shared events, common zero calibration up to coordinate changes, actual conservation of the complete source and the stated coverage. It does not follow from eleven points. A single timelike worldline, only the causal order, or only a cubic fit supplies no unrestricted continuation.

## Where entropy enters

The preceding derivation compares the local action to a spatial response directly. It has an independent finite entropy check. With [the calibrated nested disclosure](APERTURE.md) the derivative of H's Shannon entropy is
$$
 \delta S_R=\ln2\int g_R(v)F_b(v)\,d\pi_*=\ln2\,K(R)|b|^2
$$
on the concentric aperture domain of the quadrature. The slot and program frequencies are fixed, the active sign is fair, and $g_R$ is the continuous aperture weight integrated by the calibrated finite rule. By [the spatial first variation](README.md), $-\delta A_R|_V=8\pi a^2 K(R)|b|^2$. Thus for $\eta=\ln2/(8\pi a^2)=1/(4G_N)$,
$$
 \delta S_R+\eta\,\delta A_R|_V=0 .
$$
This is exact for the registered ideal quadratic profile and corrected ruler. Actual finite tickets and samples have [separate error bounds](APERTURE.md). This comparison changes area while volume is fixed. The [fixed-range volume loss](../survival/JOIN.md) is a different experiment.

The result has the structure of the [causal-diamond first law](https://arxiv.org/abs/1812.01596). Substitution of this particular H journal for physical bulk entropy, or use of its finite interval of aperture sizes in a shrinking-diamond theorem, requires further evidence. The argument here instead uses the explicit harmonic profile for the local geometric derivative. There is no identification with the full algebra of an interacting quantum field.

## What would change the physical conclusion

**Follow-up.** The [one-exposure measurement](LOCAL.md) now determines the immediate deposit. At that measured gain the [common receiver journal](SCREEN.md) distinguishes two action and area conventions. The [mixed metric perturbation](COMPLETION.md) is a conditional completion with a different radial prediction from the [statistical sign reader](RANGE.md).

* **Deposited action.** The [independent local clock susceptibility](../skywalk/GAIN.md) is $16/\pi$ per radian of a single bank's action. Ask for the change of the odd report on that bank, retaining vacancies, at fixed signed visits. The two tested couplings separate even with the same fair reference. The susceptibility alone gives no deposit per visit.
* **Shared ruler.** Track a third probe by calibrated returns or free motion on matched displaced cuts. Compare its transverse change with [the two predictions](ENVELOPE.md). A reader built from the post-launch kernel already implements one of them. It cannot select that kernel as the independent material ruler.
* **Same-source stress.** Check the full work ledger and the proper clock on the same intervention. Test the selected exposure against a replacement of equal net price and a reorientation with changed spatial support. For the controlled pair, the density assignment, duration and $G_N$ conversion above are supplied. No mass or absolute strength is inferred from them alone.
