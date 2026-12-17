# OW-30 · Independent review of the v5 receiver

**17 December 2026 · Local Partial · Forecast ⚠️ · HOLD.** The
[OpenWave dynamic test](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#simplest-test-per-criterion)
asks for “emergent ω² = k² + m² for matter waves”. The released charge
produces a measured gap and a dispersive band on this prepared guide.
The [M10 entry](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#oph-m10)
concerns a separate installed kinetic law. Here the contact rule supplies
no function of pitch. The finite, approximate band is a real improvement
in readout over the [v4 package](../../../../../openwave/30/v4/PR.md).
No official mark, submission or change of pin follows from this review.

## Independent reproduction

I read the [contact extract](../../cloud/receipts/level202-r13952/catalogue/central.json)
and [probabilities](wave.json) and replayed the 12 sites in path order
with scalar complex arithmetic, without importing the producer, sector
class or bulk transfer. Sorting the eleven contacts by priority and
placing each after its predecessors at both ends gives the left-link
slots 0,1,2,1,0,1,2,1,0,1,2. I used the stated preparation, including
the inverse first layer, with no resets at later dates.

For position $i$ compute $H_i=\sum_j E_j(i)^2/108$.
On an active link $(i,i+1)$ put $d=(H_{i+1}-H_i)/2$,
$g=\pi/4$, $w=\sqrt{g^2+d^2}$. Update the two entries together by

$$
e^{-i(g+H_i+d)}
\left(\cos w\ I+i\,\frac{\sin w}{w}
\begin{pmatrix}d&g\\g&-d\end{pmatrix}\right).
$$

Apply $e^{-iH_j}$ to each idle entry. For the echoes keep only the
first-arrival component at the selected mirror, then propagate back.
All 22 first joint hits were at $3j+1$, with minimum probability
$2.33007\times10^{-7}$. The 324 moving-launch probabilities, 72 control
probabilities and joint hits agreed within $10^{-14}$ absolute.
The [focused tests](test_wave.py) passed, including the independent
two-component interior calculation.

I decoded the half-angle independently from the trace of the rotation.
For frames $U,V$ from counts (4,5) and (7,8), respectively, the trace
is $\sum_i V_i\cdot(U_{i+1}\times U_{i+2})/\det U$, cycling the three rows.
The result $\tfrac12\arccos((\operatorname{tr}(U^{-1} V)-1)/2)$ agrees
with the reported frequencies within $10^{-13}$ radians. Only the
count-2 data and zero-pitch reference enter the signed phase.
The gaps from counts 4 and 7 on sharp copies are 0.0348287473 and
0.1044630145 radians per three writes. A separate equal-charge colour
trial gives $c^2=1/2$ in cells and three-write periods.

| Field | Largest absolute relative error in $\omega^2$ at the six small nonzero pitches | Signed error at $k=\pm0.4$ | Exact slope at zero in $k^2$ |
|---|---:|---:|---:|
| −1 | 0.02267% | −0.64685% | 0.50006754 |
| 0 | 0.02513% | −0.48234% | 0.50060806 |

The small-band approximation uses the independently calibrated speed.
Even the exact slope $p\delta/\sin\delta$ differs from 1/2. The
[continuous band bound](README.md#controls-and-scope) concerns the
ideal repeated interior. The $10^{-9}$ raw error budget is a sufficient
numerical tolerance on the sampled probabilities, with no claim about
the shot count available in the archive.

## Which distinctions survive?

* Copying the starting cell on an unread register, or disabling all
  exchanges while retaining the field phases, makes the count-2 complex
  fringe vanish. The later rotation then lacks the calibrated frame.
* In a separate sensitivity control I disabled only link 1–2
  (1119–1117) at count 2, preserving the electric diagonal, clock and
  all later visits. At $f=-1$, $k=+0.1$, the first five sampled dates
  were unchanged at seat 6. The count-8 Y probability shifted from
  0.1595645654 to 0.1292303658. The early phase alone cannot stand in
  for the later matter propagation. This is a changed schedule control.
* The archive supplies names, first receipts and contact order. The
  [v5 follow-up](../../SPEC.md#release-and-detection) supplies isolation,
  boundary fluxes, coherent matter and link preparation, alignment of
  continuing records and the calibrated detector. Equal public load
  reports permit interference. Copying the absolute launch fields could
  reveal the position. Seat 790 has an abstaining third contact, so its
  exterior balance is a preparation condition.
* The position reports infer a phase gradient over less than one envelope
  period. The timing gives a relative rotation, consistent with multiple
  frequency branches and insensitive to a common phase. The short branch,
  staggered carrier convention and one-cell scale are explicit. Guide echoes
  check a route unit on other copies. They supply no unique proper length.
  Two backgrounds change the gap. This establishes neither an absolute rest
  energy nor long-time propagation of a selected three-dimensional particle.

The test is retrospective. A useful next comparison would fix the phase and
clock conventions first, then predict a later held return on a longer guide
whose endpoints cannot yet affect that reading.
