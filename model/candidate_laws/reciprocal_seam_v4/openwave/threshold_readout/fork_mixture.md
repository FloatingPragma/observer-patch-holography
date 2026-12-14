# Do two unresolved stationary lines fake a change in the fork?

**The first stop already settles this on the seven-line guide.** Pooling
the first two lines changed the [static inversion](fork_price.md) to
.493694. The same pooled records recover the true crossing probability
.49976143 and flag the mixture. No long waiting time, extra pulse or
phase reference between copies is needed.

**2a Observer measurements (effective quantum fields).** Four local frequencies can expose a mixture of stationary lines and recover the contact probability when the two incoming populations differ. The contact comparison alone cannot establish running with probe scale.

[Input frequencies](fork_price.json) · [Results](fork_mixture.json) ·
[Decoder](fork_mixture.py) · [Independent checks](test_fork_mixture.py)

Use the same simulated Level 1 follow-up, seed 2026120113, release
20261203-electric-seams-v1, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The calculation uses only columns 2,3,8,9 of each line in the receipt,
in units of 10⁻¹⁰. The independent sharp transfer at B, the receiver at
8 and the summed delays are all withheld.

## A crossing probability even for unknown mixtures

On fresh copies ask for the lower at 0 and 4 immediately before their
contact B, giving probabilities p and b. Give the lower at 0 a phase
−i or +i and read its probability at 0 immediately afterwards, u or v.
Their mean cancels the interference of the two possible inputs. Since
their two-by-two visit is unitary with crossing probability T,

    (u+v)/2 = (1−T)p + T b,
    T = [(u+v)/2 − p] / (b−p).

This identity allows arbitrary incoming mixtures and coherences on the
single-marker fork, with phases applied to the same preparation law.
When p=b the mean is blind. A uniform mixture over positions is unchanged
by either phase and any visit strength. Use the independent sharp
4-to-0 transfer in that case.

The deposited probabilities are at release and one sweep later. For
a **stationary mixture**, the probability on either side of each cut
returns every sweep. Only its one contact can change that probability,
so each visit leaves the unpulsed populations fixed. A does not touch
0 and commutes with its phase. C cannot change the answer at 0. Thus
the deposited timing gives exactly the local test in this class.
For a general input take b just before B rather than at release.

## One line or several?

Let λᵢ be the sweep multipliers and pᵢ the probability of the lower at 0
on each stationary line. Every pᵢ is positive. A zero at any holder
would persist at each visit boundary by the cut argument above and
propagate to every neighbour because all transfers are nonzero. This
also proves simplicity, since two independent vectors with the same
multiplier would have a combination vanishing at 0.

With D the unpulsed stay amplitude at 0 through a sweep, |D|²=1−T.
For line weights aᵢ put wᵢ=aᵢ pᵢ/p. The pulsed amplitude on 0 relative
to its unpulsed value is 1+(z−1)D/λᵢ for z=−i,+i. Expanding the two
frequencies therefore gives

    Z = Σ wᵢ D/λᵢ = 1 − T(p+b)/(2p) + i(u−v)/(4p),
    V = 1−T−|Z|² = (1−T) Σᵢ<ⱼ wᵢwⱼ |λᵢ−λⱼ|².

For 0<T<1 this is zero precisely on one line. With chord separation
at least c and index j maximizing wᵢ, the sum of squared weights is at
most wⱼ. Thus

    1−aⱼ ≤ (p/min pᵢ) · 2V / [(1−T)c²].

The qualitative result needs no angle values. The numerical bound uses
the same model separation calibration c=.219 and the least leaf rate
from the supplied complete line bank. It would need fresh calibration
on an unknown spectrum. It also assumes stationarity. Changing the
phase at 8 by π can preserve all four probabilities while reducing
whole-sweep return fidelity below .95. This control fails stationarity
and demonstrates why the four readings alone cannot certify it.

## Resolution and independent control

Allow 10⁻⁹ total absolute error per probability, including rounding.
For ε that large, T costs at most 2ε/(|b−p|−2ε) by the convex mean
identity. The [rational calculation](fork_mixture.py) propagates this
through the two parts of Z and their squares. All tested T errors stay
below .00000017 and V errors below .00000034. For each of the fourteen
supplied lines the records bound any other stationary weight together
below .000111. Each equal first-two mixture gives V above .00637.

| Contact | All seven estimates and the pooled estimate | Independent sharp visit | Pooled V |
|---|---:|---:|---:|
| Registered | .49976143 | .49976143 | .006379 |
| Both leaf turns reduced to 3π/16 | .30851380 | .30851380 | .008586 |

At fixed g=π/4 the [joint rotation](fork_price.md#precision-and-scope)
on the registered short branch gives .009255 < χ < .009263, including
the pooled trial. This inference uses the electric square and known
turn. The four probabilities directly determine T, leaving the sign
of detuning and its separation from an unknown exchange price open.

**OW-23.** These controls distinguish a changed local interaction from
mixing stationary lines on one apparatus. The lines are supplied
preparations. The open comparison is a change of effective coupling
on the same interaction at independently calibrated probe scales,
predicting its onset from the model's lightest charged excitation
without fitting the comparison. This fork establishes no such onset.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
python -B -m "$m.fork_mixture"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_fork_mixture"
~~~
