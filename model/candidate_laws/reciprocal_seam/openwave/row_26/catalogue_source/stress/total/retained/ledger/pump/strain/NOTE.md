# A two-count test for pressure

**One of the three existing deliveries suffices to price the first-order response of the whole mixture to strain.** The owners need the signed electric mean at just two waits on fresh copies. This remains true if a small deformation mixes the stored oscillation with other modes of exactly the same frequency. It applies to a clamped quadratic generator on the additive clock under the conditions below.

[Replay](read.py) · [Receipts](readings.json) · [Independent controls](test_strain.py) · [Scalar reductions](Trace.lean) · [Delivery and receiver](../NOTE.md) · [Clock price](../clock/NOTE.md)

The [support argument](../../../../../../../tagged_mass_response/released_source/MATCHED_RIM.md) removes changes of basis and unchanged holder terms. It leaves a potential energy response to physical strain. Here the single remaining scalar on a specified oscillator and support class is a **measurable ratio derivative**. Changes confined to the exterior give zero exactly. The original records lack a measured change of proper scale across the source.

A [two-contact timing comparison](hands/NOTE.md) removes variation of the elapsed interval relative to a bridge energy. Held readings can test the [shape of a colour display](shape/NOTE.md). The [six-station experiment](scale/NOTE.md) rejects one way of using first arrivals for a physical dilation.

## What to read

Use release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. This is a calculated follow-up. After the four drives on the registered chart, the owners of the twelve contacts around faces 77348 and 77458 compare the same sum $X=d^\top E/12$ as in the transfer. Take the half difference of the means with opposite overall signs. Choose $(m,n)=(57,-19)$ on calibration copies. At launch the signed electric displacement vanishes and the magnetic displacement is $-114$ in the face difference. Keep the sign and ticket on these copies.

Clamp the perturbation **after** launch for one or two equal local intervals, with unchanged endpoints of the readout, no intervening measurement and a common elapsed-time calibration. Define
$$
 R(s)=X_2(s)/X_1(s).
$$
The original readings are $X_1=-38$, $X_2=-152/3$, hence $R(0)=4/3$. For a homogeneous logarithmic strain of proper lengths $s$, the virtual-work contribution to integrated pressure, in the same units as the stored 814.71349, is
$$
 \boxed{\Delta\Pi=-\Delta\langle\partial_s H\rangle=\frac{3249}{5}R'(0)}.
$$
In particular, a null response under a physical dilation of nonzero first derivative would certify pressure cancellation within this class even without knowing the magnitude of that derivative. A finite error bound needs a lower bound on the achieved strain.

## Why a single ticket suffices

Use canonical coordinates for the oscillation. With $Y$ the signed face flux difference divided by two and $w=\sqrt5$, take
$$
 (q,p)=\sqrt{w/9}\,(X,(Y-X)/w).
$$
Their bracket follows from $[X,Y]=9i$. At zero strain one advance rotates this plane by $R_\theta=\cos\theta\,I+\sin\theta\,J$ where $J(q,p)=(p,-q)$, $\cos\theta=2/3$, $\sin\theta=w/3$. The excess second moment of the six signed deliveries together is $\nu I$, $\nu=722/w$, by the measured ticket weights. The [additive generator](../clock/NOTE.md) has frequency $\theta/h$ for $h=1/3$. The mean energy is $\nu\theta/h$.

Assume a differentiable quadratic generator on a common canonical space, with a fixed time interval $h$. The unperturbed generator splits into this plane and an arbitrary complement. That complement may include supports. Between delivered and blank preparations the only changes are the indicated displacements. In particular the clamped supports have identical marginal preparations, and there is no changed correlation with them. Arbitrary strain derivatives of the quadratic coefficients, including couplings to the complement, are allowed. Constant terms cancel between preparations and linear ones cancel between signs. A changed controller, an exceptionally long measurement whose duration diverges as strain vanishes, or a change of the actual launch requires its own accounting.

Let $M(s)$ be the plane block of one advance, and $D(s),B(s)$ the off-diagonal blocks into and out of the complement. They vanish at zero. The plane block after two advances is $M^2+BD$. On input $(0,p)$ the first component of $M^2(0,p)$ is exactly $\operatorname{tr}(M)$ times that of $M(0,p)$. The extra term $BD$ is second order. Thus $R'(0)=\operatorname{tr}M'(0)$. No spectral gap between this plane and the supports is needed.

Write $G$ for the plane block of the derivative of the symmetric Hamiltonian matrix, using $H=z^\top H_{\rm mat} z/2$ up to affine terms. Differentiating the exponential of the generator gives
$$
 \operatorname{tr}M'(0)=\int_0^h
 \operatorname{tr}\left(R_{(h-t)\theta/h}JG R_{t\theta/h}\right)\,dt
 =-h\sin\theta\operatorname{tr}G .
$$
The last equality uses cyclicity and symmetry of $G$. The pressure contribution is $-\nu\operatorname{tr}G/2$, proving the formula. The [Lean checks](Trace.lean) cover the two-count multiplication, trace contraction and coefficient. The Hamiltonian identification, differentiation and virtual work are analytic inputs.

Any infinitesimal canonical relabelling contributes a commutator whose compressed trace vanishes. A mere reassignment of the same total energy among contacts has no effect either. In contrast a fractional change of the interval contributes an additional clock term. If $h$ depends on strain, add $\Delta E\,h'/h$ to the boxed right hand side. The physical clock calibration matters.

## Which changes cancel

The controls alter the two updates virtually. With $\Phi=AB$ use
$$
 \Phi'=\Phi-C^\top G_e E/3,\qquad E'=E+C G_b\Phi'/3.
$$
The registered values are $G_e=I$ and $G_b=A^{-1}$. For one fixed control parameter $s$ each signed step uses the same gains. Let $u=e_0-e_1$ so $Cu=d$ and $C^\top d=6u$. Starting from zero electric displacement and $\Phi=-114u$ gives
$$
 R=2-\frac{d^\top C G_b C^\top G_e C G_bu}{9d^\top C G_bu}.
$$
Consequently only the sum of two projected gain derivatives enters
$$
 R'(0)=-\frac23\left(\frac{d^\top G_e'd}{12}+\frac{u^\top G_b'u}{2}\right).
$$
Changes elsewhere that preserve $G_e d=d$ and $G_bu=u$ leave every later displacement unchanged. This includes arbitrary changes of the shared face's weight with these two interior gains fixed. Proper dilation of the interior is a separate question.

| Calibration change | Ratio | Minus clock work derivative |
|---|---:|---:|
| Exterior gains only | $4/3$ | 0 |
| One of the twelve electric gains to $1+s$ | $4/3-s/18$ | $-361/10$ |
| Two magnetic gains to $1+s,1-s$ | $4/3-2s^2/3$ | 0 |
| Both magnetic gains to $1+s$ | $4/3-2s/3$ | $-2166/5$ |
| Both magnetic gains to $1+s$, electric gains to $1/(1+s)$ | $4/3$ | 0 |

The opposite changes leak out of the oscillator at first order. The reciprocal change alters both electric means while leaving the ratio fixed. The one-contact comparison resolves a nonzero derivative even with leakage. These are controlled response calculations on the same wiring. None supplies a proper mechanical calibration.

**Why keep both waits?** On this calibration ticket the first mean alone misses the single electric gain entirely. The second mean can hide an even larger change. Give the two faces a common magnetic gain $b=1+s$ and every electric contact gain $(3b-2)/b^2$. Then $X_2=-152/3$ is exactly unchanged but $R=4/(3b)$, giving minus the work derivative $-4332/5$. If those gains were the physical strain response, the field contribution to energy plus pressure would be negative despite the positive stored work. Either single reading can therefore lose the sign information on the class of reciprocal updates. The two together remove this ambiguity.

For the five tabulated controls the centered difference at $\pm1/16$ is exact. Each denominator exceeds 35 in magnitude and each absolute ratio is below $7/5$. With error at most $1/256$ per signed mean the resulting price error is below 2.8. For a physical control include finite-difference bias, conversion of the strain and clock errors. A change in the complete work of the launcher or a support that depends on the ticket can enter even when the ratio is unchanged. The two-count test isolates a route to the pressure term in [the static balance](../../NOTE.md) without postulating a spatial momentum for an electric current.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.strain
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -m "$m.read" --full --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Trace.lean")
~~~
