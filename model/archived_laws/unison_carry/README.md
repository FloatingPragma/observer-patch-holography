# Can a charged carrier reach the last encounter?

Unison Carry removes the link saturation that stops an isolated
[Induction](../unison_induction/README.md) carrier. In the one-pair
sector it predicts the capture address and every signed excess from
contact words. The prediction holds for any route to settlement in
that sector. An ordinary tag on the load could also reach that address.
The final law remains open.

## 1 · Substrate

Each link starts a report with extra flux $j$ in $\{-1,0,1\}$.
[The rule](law.py) allows a crossing to write one more unit.
There is one visit to a link per report, so the temporary register
needs only the five values from −2 to 2. Read the excess $m$,
which equals $+3$ at $+2$, $-3$ at $-2$ and zero otherwise.
Write $m$ at the lower end and $-m$ at the upper end.

Subtract $m$ from $j$ and add $mY$ to the ordinary electric update.
This leaves the combined central reading unchanged at the transfer
because the central component of $Y$ is one. Later link rotations
can change. The two endpoints retain their signed excess records.
For each outcome the map $j\mapsto j-m$ is injective. Amplitudes
with the same record stay coherent. Distinct outcomes lose their
relative phase. The code samples the commuting link measurements
together, after the visits and before the field update. No subsequent
visit on this report uses the same link register.

Let $B$ be the oriented divergence and $D$ the running signed sum of
excesses. On each branch the charge $q$ and occupation $n$, including
deposits, obey

$$
B(j+D)=q(n-n_{\rm start}).
$$

The [ordinary field balance](../unison_induction/LAW.md)
then gives $B(c+j)=\ell-\ell_{\rm start}+q(n-n_{\rm start})$ for
the measured central channel and load $\ell$. The implementation
accumulates $D$ only to check this identity. The real electric field
and growing journals remain part of the cost. The bound of five
values concerns only the extra link register.

### Why the endpoint is exact

Give home 0 a double, home 11 a vacancy and every other home one unit.
Place the excitation at 0. Keep the ordinary ballots and offers.
Before strict repair there is exactly one double and one vacancy.
No two like charged loads can meet. A hold leaves the excitation at
the double. A transfer carries it with the double because both
directions have a partner in the temporary register. A detector cannot
absorb it at the end of such a report since it occupies a double.
The excess measurement preserves its address.

At strict repair the double and vacancy both become single. The
excitation stays at the double's incoming address. All loads are
single thereafter and that address has changed, so the detector
there captures it on this report. This proves the claim by induction
over visits, for any permitted order and either sign. The same
fair-sign argument as for Induction gives almost sure settlement.
This proof does not cover multiple pairs or arbitrary other openings.

## 2a · Observer measurements and effective quantum fields

[The packet calculation](release.py) reads visits and contact words.
It counts each oriented double transfer and predicts every excess.
The strict contact determines the deposit home and report. This
calculation withholds all excess records, electric closes and capture
answers. It uses the delivered contact words through the last report,
so it is a conditional prediction within a settled record.

All 712 settlements reproduced those predictions. The first 320
use the [same openings that exposed the saturation](../unison_work/README.md#why-does-induction-miss-a-terminal-home).
The remaining 392 are separate releases. Positive and negative trials
at the same fresh bookings share noise.

| Bookings | Line | Terminal matches | With excess | Excess events | Different end address |
|---|---|---:|---:|---:|---:|
| Level 0 control | Negative | 256 / 256 | 47 | 152 | 241 |
| Level 1 control | Negative | 64 / 64 | 33 | 280 | 63 |
| Level 0 fresh | Negative | 128 / 128 | 14 | 59 | 116 |
| Level 0 fresh | Positive | 128 / 128 | 14 | 59 | 116 |
| Level 1 fresh | Negative | 64 / 64 | 29 | 405 | 63 |
| Level 1 fresh | Positive | 64 / 64 | 29 | 405 | 63 |
| Level 2 fresh | Negative | 8 / 8 | 6 | 235 | 8 |

For distinct endpoints, the signed sum of the three electric closes
minus the recorded load change estimates $q$ at the receiving home.
Reverse the subtraction at 0. Each estimate has noise variance 9.
For a return to the same address the net charge cut vanishes, so the
table keeps such trials separate from the charge estimates.

Across 187 fresh negative releases with different endpoints the source
and arrival means were −1.159 and −0.854. Their four standard error
half widths were 0.878 each. Across 179 fresh positive releases the
means were 0.865 and 1.146 with half widths of 0.897. The two cuts can
share noise. The samples do not fix charge precisely at Level 2 alone.

## 2b · Emergent consensus universe

Homes 0, 6 and 11 verify the contact histories and their own seals.
The carrier and a classical tag on the double predict the same endpoint.
The sign and free phase cannot change the path in this sector. The
offer difference cancels the shared field shift, and the only occupied
amplitude acquires a common phase. This gives no measured inertia,
clock rate, spatial range or electron identification. A second body
or a reference that makes two histories interfere would be needed to
test more than the tag.

## Replay

Use the [Induction replay environment](../unison_induction/README.md#replay).
The Collider runs every forward load pass. Python implements the
additional register and detector. Reversing independent visits in
the NumPy replay must reproduce each complete settlement.

```sh
python -m model.candidate_laws.unison_carry.release "$LDC" carry 5
python -m pytest -q model/candidate_laws/unison_carry
```

With NumPy 2.3.5 the local replay manifest SHA-256 was
`320bfb017ffdc92671197307eba8a2b506e882e4447047e1fb67d751a22ad438`.
Archive timestamps and numerical libraries can change this identifier.
