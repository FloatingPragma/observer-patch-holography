# What the late phase tells observer 8

**The source phase recovers the earlier gain. The receiver sees a change
in amplitude as well.** On opening 202612904 observer 8 has both vertex
14 and vertex 12 on its face. Reversing the two offers at 69 on write
three changes the gain there from 0 to 1. The first difference at 14
occurs on write four. That reading predicts the change in the 8–11 close
on the same write and the four changes at 12 on write five.

[Settlements](../refinement/README.md) · [Phase reader](phase.py) ·
[Receipts and contrasts](phase.json) · [Tests](test_phase.py)

## 2a · A comparison of completed L1 Latch histories

This retrospective check uses **all six** write-three swaps from the
[late and repeat deliveries](../refinement/later.py). Each pair has
matched additive noise. Time zero is the first active loop reading.
Writes three, four and five have times 2, 3 and 4 on that origin clock.
The proper duration $\pi/(6\log 3)$ per period remains conditional.
Observer 8 uses the remote readings after delivery. This comparison
requires two matched histories and their shared orientation.

| Opening | Contact | Gain change | Bridge to 12 | Largest error at 12 |
| --- | ---: | ---: | --- | ---: |
| 202612903 | 68 | +1 | 61, 63 | 0.257 |
| 202612904 | 69 | +1 | 61 | < 1e−11 |
| 202612905 | 68 | −1 | 61, 63 | 0.497 |
| 202612906 | 77 | −1 | 63 | < 1e−11 |
| 202612907 | 64 | +1 | 60 | < 1e−11 |
| 202612907 | 68 | +1 | 61, 63 | < 1e−11 |

**Recover the gain.** Use the [radial response](../refinement/ordinary.py)
to subtract the outgoing common offer from each recorded close. This
gives the central reading $m_j$ at the end of write $j$. The initial
turn $\theta$ follows from the first pair of offers. The doublet block
of its generator has trace $-1$. Each subsequent drift adds $-m_j/6$
to half the argument of the doublet determinant. For an oriented circuit
with signs $\sigma_e$ the half-phase before write $w$ is

$$
\phi_w=\sum_e\sigma_e\left(-\theta_e/2-\sum_{j<w}m_{j,e}/6\right).
$$

Use only the ordinary arm through write three for $\phi_4$. The
doublet trace $z$ of a unitary two by two matrix is $r e^{i\phi_4}$
for real $r$, since removing the half-phase leaves determinant one.
A single changed gain $\delta$ on edge $e$ adds $\delta Y$ to the
[momentum](../../../unison_loom/reader.py), with doublet block
$-i\delta I/2$. It commutes with the other terms. One drift multiplies
the source trace by $e^{i\beta}$ with $\beta=-\sigma_e\delta/6$.
For the nonzero matched complex report difference $\Delta z$,

$$
\beta=\arg\left[-(\Delta z)^2 e^{-2i\phi_4}\right].
$$

The square cancels the unknown sign of $r$. The bound
$|\delta|\le2$ removes the branch ambiguity. Both endpoints separately
recover the withheld gain change within $10^{-11}$ in all six pairs.
This inference uses the supplied response and the known source address.

**Predict the relay.** At a bridge $b$ shared by source vertex $v$ and
12, the ordinary and swapped arms have equal incoming central reading.
With unchanged gain and matched offers, the close changes only by
the central part of the circuit force. For degree $d_v$ and triplet
trace $z_3$ this gives

$$
\Delta c_b=-\frac{2\sigma_{vb}}{5d_v}
  \left(2\,\Im\Delta z_3-3\,\Im\Delta z\right).
$$

All five bridges in the four isolated comparisons pass within $10^{-11}$.
On 202612904 the predicted and measured changes agree at −0.01873388.
For the next reading at 12 use just the lower numbered endpoint's
inferred gain change, the ordinary opening and ordinary gains through
write four. Advance the full matrix response with that one kick.
All 16 component differences agree within $10^{-11}$. Reversing the
inferred gain sign gives a maximum error above 0.03 in every pair.
The two misses in the table have extra gain changes on the circuit
of 12 at write four, on 61 for 903 and on 5 and 63 for 905.

## 2b · Can the phase date a direct flight?

A phase rotation alone would keep $r$ fixed. With half-phases $\phi$
and $\psi$ read separately from the two arms, this requires

$$
\Re\left(\Delta z\,e^{-i(\phi+\psi)/2}\right)=0.
$$

All twelve source readings pass. At 12 the absolute residual in the
four isolated pairs ranges from 0.0002055 to 0.02708. Independently,
the ordinary matrix prediction for $z$ gives
$\big||z+\Delta z|-|z|\big|>0.0002$ in every case. Reading a frequency
shift at 12 by applying the source formula would mistake amplitude
conversion for a change of phase.

The [hand exchange](../../law.py) requires a nonzero gain. All five
bridges have zero gain on both arms at writes four and five. On 904
the changed hand at 13 already gives a minus sign on write three and
is reset. No hand traverses bridge 61 during the measured relay.

The phase measures the kick and its next response. It supplies no
independent flight clock or angle out of the surface. The surface
relay accounts for these differences. The [three-trip timing
comparison](../refinement/BUDGET.md) also allows a direct expanding
flat spatial chart with gain-time emission, or a positively curved
chart with loop-time emission. Those charts predict times alone.
An independent path or redshift measurement would have to distinguish
them while accounting for the amplitude response.
