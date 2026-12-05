# What the six ring stations can infer from position readings

The six observers read the stocks on their ring in the order 1597173359,
1597173356, 1597173345, 1597173347, 1597173346, 1597173358. The first is
the mouth adjoining source guard 1597173357. A position record gives the
address that saw the tag when the other five stations saw the chosen medium.
The seventh bin contains every other outcome. On each release all six ring
bonds and all twelve source bonds carry the booked coherent material
comparison. Fresh primary repair services and independent electric face
steps are parked during this comparison. The two cuts of Level 202 release
`20261203-electric-seams-v1` give the same enrolled circuit. The preparation
replays the five repairs on the two-birth source, retaining its collars and
electric records. [Manifest digests and raw station wiring](../source_force/readings.json)

## Preparation and local energy calibration

Let $t,m$ be distinct stock labels with equal electric charge. The seven labels
give ten ordered tag/medium choices. Their charge classes are $\{0,4\}$,
$\{1,2,3\}$ and $\{5,6\}$. Exchanging tag and medium registers zero electric
transfer on a free ring bond. The colour and lower/double rings have a charged
background. Only the *replacement* of medium by tag has zero charge in every
case. The open source contact retains every charge transfer.

On the isolated ring every one-tag preparation gives hopping matrix element
$-1/2$ between neighbours and the same diagonal at all six sites. The latter
is $1+2\kappa(\mathrm{load}(t)-\mathrm{load}(m))^2$. The recurrence checks all
six launch columns for every pair. Their free winding energy differences are
identical.

For neighbours $a,b$, supply a sharp tag at $a$ and medium at $b$ on
matched replicas. Commission a parity-preserving exchange measurement on
their bond with projective updates $(I\pm S_{ab})/2$. The dressed swap
$S_{ab}$ moves the tag to $b$ with the same seam reading because the two
labels carry equal charge. The observers retain both parity flags. Each
occurs with probability one half and prepares the corresponding real
standing packet $(|a\rangle\pm|b\rangle)/\sqrt{2}$. The projective update
is part of the launch apparatus. Subsequent material evolution predicts
the position records conditional on that flag.

For an edge away from the mouth, mix each flagged launch equally with
fresh trials carrying a mouth-localized tag.
This keeps the mouth marginal half tag, half medium on every edge and both
phases. The localized subensemble appears with the same weight for both
signs. Inverting the tag and medium therefore leaves the presented source
load equal for each *unordered* pair. The two source arms have guard labels
4 and 0, respectively. Their separately computed twelve-bond energy
differences are $33/2$ on the vacancy/upper pair, $49/2$ on each colour pair
and $65/2$ on the lower/double pair. [Energies and all outcome contrasts](position-forces.json)

## Invert the six position comparisons

For the right-hand receiver $b$, form its positive-minus-negative launch
probability, then take held guard minus ordinary guard. Denote the result by
$F_b(s)$ at booked material exposure $s$. In the calibrated hopping units
$-F_b''(0)/w$ measures the change in energy difference from $a$ to $b$ for a
static diagonal force; $w$ is the coherent launch weight. An additive constant
in the energy has no effect. To compute the initial reading for each projector
$P$, apply the full coherent material operator to a tag localized at either
end. Its phase-reversed second derivative is

$$4\operatorname{Re}\langle H a,P H b\rangle
 -2(\mathbf{1}_{P(a)}+\mathbf{1}_{P(b)})\operatorname{Re}\langle H a,H b\rangle.$$

This follows by twice differentiating the projector probability on the
normalized launches. Each vector includes the unobserved source and every
oriented electric pointer. The opposite changes in the two endpoint bins,
zero in the other five bins, and closure around the ring test the proposed
gradient interpretation. A source change in any of those residuals rejects
the fitted diagonal potential. [Executable forward and inverse](position_forces.py)

Average the gradients of the two tag/medium orders at fixed loading and sum
them from the mouth along the ring. This gives five independent common
potential differences within the model of fixed hopping, a common diagonal
potential and a contact contrast odd under tag/medium reversal. The common
part measures the sum of all contributions even under this reversal.
Distinct physical causes with cancelling gradients would give the same
records. The half-difference gives the tag-specific contrast
at the mounted contact. All five matched pairs give a flat common potential.
The mouth contact contrast of label 0 relative to 4 is $-17$ in native
material units. Each colour contrast is zero. Label 5 relative to 6 gives
$-16$. Four independent stock contrasts are identifiable within the three
charge classes. The third colour-pair contrast checks their closure.
Differences between charge classes require other probes.

An independent sharp-contact calculation uses the difference between the
two guard settings' costs for each presented stock. Its differences agree
with all ten releases. Switching off the load-contrast term at fixed
exchange, wiring and hardware changes the three results to $-1,0,0$.
Applying a declared additional position potential to the held one-tag
sector gives relative potentials $[0,-3,-2,1,-2,-4]$ in all five pairs.
This is a calibrated sensitivity control.

## Finite position measurements

On the two neutral-background encodings the independent sparse propagator
evolves the coherent positive and negative launches on all 18 bonds at
$s=1/1024$ and $s/2$. Every endpoint probability interval includes the
unitary Taylor remainder and outward rounding. The deposited intervals are
simulation probabilities. Sampling noise in a physical counter would require
an additional error budget.

Use $D(s)=-2F_b(s)/(w s^2)$. The real preparation and real material generator
give an even probability in exposure, with $F_b(0)=0$. The combination
$(4D(s/2)-D(s))/3$ removes the fourth-order probability term. In the
occupied neutral-background sector all stocks are 0, 4 or 5. Each bond's
positive operator has norm at most nine, so the spectral width on the 18
bonds is at most 162. For any one probability the sixth derivative has
magnitude at most $162^6$, by six commutators with the centered generator.
After the four phase/source readings, the remaining extrapolation error is
at most $4\,162^6s^4/864$. The common mouth-localized subensemble cancels
algebraically. The separate coherent subensemble supplies the finite records.

On the edge from 1597173359 to 1597173356 the two encodings bracket the
gradients at $[16.923,17.077]$ and $[-17.079,-16.921]$. At every edge away
from the mouth both intervals contain zero and lie within $[-0.081,0.081]$.
Later source recoil can change a common finite-time reading. These gradients
constrain the initial response of this reader. The ring addresses, conditional
tag and booked exposures do not give proper radial distances, a calibrated
free-fall clock or a gravitational coupling.

```sh
python -B -O -m model.candidate_laws.reciprocal_seam.openwave.row_26.material_equivalence.position_forces
```
