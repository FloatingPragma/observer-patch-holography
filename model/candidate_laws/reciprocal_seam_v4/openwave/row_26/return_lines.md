# Six lines in the return to 288

**Observer 288 can recover every phase visible in a local colour return,
with its normalized weight, without preparing individual modes.** The
first six sweeps predict both signed probabilities on the seventh.
The complete trace on this one-marker guide follows with a separate
dimension argument. A proper frequency or an area requires further
calibration.

[Signed probabilities and weights](return_lines.json) ·
[Exact inverse](return_lines.py) · [Independent replay](test_return_lines.py) ·
[Mode-by-mode experiment](phase_source.md)

## 2a · One local launch and a binary answer

Use the [six-holder registration](six_radii.md) on 288–291–290–481–483–480,
Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The receipt carries the earlier chart and digests. This is a simulated
follow-up with those five bridges, equal positive charges and fixed
exterior. Repeat A on 12 and 34 then B on 01, 23 and 45, numbering
the holders from zero. At 288 each sweep takes two continuing records,
including the wait on A.

Use a [booked colour ray](../row_27/port_pulse.md) a and its orthogonal
conjugate b. In one transported frame prepare the five others in b and
288 in \(h=(b+a)/\sqrt2\). Book the signed phase \(e^{\pm i\pi/6}\)
on a before release. The same pulse on the b spectators does nothing.
After n sweeps ask 288 for h. Use a fresh copy for each stop and sign
and keep all trials. The preparation, alignment and sharp analyser are
supplied. A separate launch check with analyser \((b+ia)/\sqrt2\)
must give \(3/4,1/4\). An unread record distinguishing a from b at
launch destroys the interference.

The all-b alternative stays fixed. On the one-a alternative let F be
the sweep after removing the same electric phase from both alternatives.
Only a return to 288 has the same five spectator colours as the all-b
alternative. The two probabilities are therefore
\[
 p_\pm(n)=\tfrac12[1+\Re(e^{\pm i\pi/6}m_n)],\qquad
 m_n=\langle288|F^n|288\rangle
 =2(p_++p_- -1)/\sqrt3+2i(p_--p_+).
\]
The [test](test_return_lines.py) propagates the complex port vectors
through the exchanges on all 729 colour words.

## A count that does not assume six lines

Here \(m_0=1\). For n from 1 through 6 the measured quantity in the
simulation is
\[
 (m_1,\ldots,m_6)=(1-i)(1/2,1/4,1/4,3/16,3/16,9/64).
\]
Assume a common positive normalized measure on the unit circle giving
\(m_j=\int z^j\,d\mu\), as guaranteed by the repeated unitary and
matched input and output. Use conjugates for negative indices.
The matrix \(T_d=(m_{k-j})_{0\le j,k<d}\) has
\(\det T_6=1/32768\). Thus at least six different phases contribute.
The kernel of \(T_7\) gives the ascending coefficients of
\[
 P(z)=(z-1)(z+i)(z^2+iz/2-1)(z^2+3iz/2-1).
\]
Since \(\int|P|^2d\mu=0\), these six roots exhaust the support.
Integrating each degree-five cardinal polynomial
\(P(z)/[(z-z_j)P'(z_j)]\) gives the unique weights.

| Phase factor \(z=e^{-i\omega}\) | Weight at 288 |
|---|---|
| \(1,-i\) | \(1/6\) each |
| \((\pm\sqrt{15}-i)/4\) | \(1/6\pm\sqrt{15}/30\) |
| \((\pm\sqrt7-3i)/4\) | \(1/6\pm\sqrt7/42\) |

**Held prediction.** Integrate \(zP(z)\) to obtain
\(m_7=(15-3i)/64\) at local write 14. The pass probabilities are
\((128+15\sqrt3\pm3)/256\). Direct propagation agrees.
For a control change only the far-end operation, flipping a at 480
after every sweep. This is an extra addressed intervention, equivalent
to six booked exposures, with its duration separate. Every return
through sweep five agrees. At six the moment changes by \(-i/16\)
and the two probabilities by \(\pm1/64\). Hence a shorter prefix of
this experiment cannot determine the spectrum with that boundary
choice left open. The intervening A waits at 288 duplicate the
preceding readings.

**Resolution.** With \(m_0=1\) fixed and absolute errors at most
\(\epsilon\) per signed pass, moment errors are at most \(4\epsilon\)
by the four error corners. Then \(\|\delta T_6\|\le20\epsilon\)
and \(\lambda_{\min}(T_6)\ge1/\operatorname{tr} T_6^{-1}=1/1548\).
At \(\epsilon\le1/32000\) at least six phases are still required.
Exact support on six lines needs more than a finite error bar.
For any positive normalized measure within the first six tolerances,
write c for the coefficients of P. Then
\(\int|P|^2d\mu\le4\epsilon\|c\|_1^2\), with \(\|c\|_1<27\).
Cauchy–Schwarz on \(zP\) bounds the seventh moment error from the
ideal prediction by \(54\sqrt\epsilon+104\epsilon\), below .055 at
\(10^{-6}\). Include independent held errors separately. These are
required precisions, with no archived precision claim.

## 2b · What would this count mean at a boundary?

* On the independently specified six-dimensional one-marker sector
  all six phases must be simple. Thus the normalized trace gives each
  \(1/6\). Already \(\operatorname{tr}F/6=1/6-i/2\) differs from
  \(m_1=1/2-i/2\). A local measurement alone cannot count unseen
  sectors or multiplicities. Allowing the other orthogonal marker
  colour adds another equal-action copy invisible to this launch.
* The weights are those of the end launch. On a fixed one-marker
  preparation the local colour has no coherence between a and b.
  The same signed test gives \(1/2\) on every stop even for the
  [dephased and outer sources](six_radii.md) with mean total scores
  \(8/3\) and \(7/2\). Running the pilot on replacement copies also
  keeps F fixed. Measuring [occupations of a prepared source](branch_meter.md)
  is a different experiment.
* The phases are modulo \(2\pi\) per two writes. The path has closed
  reflecting ends for the marker. To read a physical boundary coefficient
  one would still need a proper interval per sweep, a frequency branch,
  the same propagating field with its physical boundary condition on
  independently identified regions, and control of modes and errors over
  a spatial spectral range. These six lines provide no area response to
  the source by themselves.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.return_lines`
from the repository root.
