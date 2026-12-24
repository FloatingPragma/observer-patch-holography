# Can an owner see an earlier turn without knowing the delivery time?

**On 146 Spindle settlements the final signs rule out a stopped
triplet during repair.** This remains true when every owner has
a different unknown phase for each free rotation during delivery.
For a common angle the comparison leaves 0.4172 to 0.6566 radians
per active label modulo a turn. In the matched Loom control every
doublet angle remains possible. The final law has not been found.

[Preparations and receivers](README.md) · [Plan](DESIGN.md) ·
[Reader](terminal.py) · [Results and counts](terminal.json) ·
[Independent calculation](audit.py) · [Tests](test_terminal.py)

## 2a · What the owners disclose

The two shared deliveries end with the active records. Each owner
also keeps a private sign when sealing its copy. Compare these signs
separately. Verify every [local seal](../../unison_loom/seal_clock.py)
against the shared digest and the received commitments. The analysis
checks the recorded delay against the routing of the receipts.
There is no conversion from delivery count to proper time.

Take each owner whose last reset or preparation precedes the final
active report by 1 through 48 labels. The retained arm of the
experiment uses 36,828 owners from the 146 starts outside the paired
transmissions. Another 2,058 owners belong to the fourteen paired
settlements. Label numbers refer to the owner's own record. Two
owners need never have started their hands together.

## 1 · What survives arbitrary phases?

Every exchange triggers a reset. After the last reset all of this
owner's pulses are local. Start with the [prepared hand](../CLOCK.md).
Use the three opening differences in their reported order at each
active label. On the triplet let \(P\) project onto the marked
axis and \(Q=I-P\). The free turn is \(P+e^{-ix}Q\) before the
three pulses. The doublet free phase commutes with the pulses.
The [reader](hands.py) multiplies the local matrices, keeping
polynomial coefficients in \(e^{-ix}\). No propagating link enters.

At the end of repair split the triplet at the analyser into
amplitudes \(A(x)\) along \(P\) and \(B(x)\) along \(Q\).
Let \(C\) be the doublet amplitude with its free phases removed.
Each amplitude includes the analyser normalization. Give every
owner independent freedom in the two phases \(u,v\) of modulus one.
The plus probability is

\[
 m=|A(x)+uB(x)+vC|^2.
\]

This allows **any** total doublet phase in repair and delivery
and any free triplet phase in delivery. It retains the analyser,
the pulse calibration and the free rotation axes. An unrestricted
change of analyser could defeat the comparison. With
\(S=|A|+|B|+|C|\) and \(M=\max(|A|,|B|,|C|)\), the triangle
inequalities give the complete amplitude interval
\([\max(0,2M-S), S]\). Alignment attains the upper end.
Point the two smaller contributions against the largest, or close
the triangle if possible, for the lower end. Continuous phases fill
the interval. Loom has no active triplet splitting. Its unknown
doublet phase absorbs the entire timing change exactly.

### Covering all angles and variable rates

Divide one turn into 2,048 cells. Evaluate the polynomials at
the centres by a Fourier transform. For an angular departure
\(\delta\) from a centre remove a common triplet phase by rotating
it through \(\delta/2\). The doublet phase is free. The triplet
operator changes by at most \(2|\sin(\delta/4)|\le|\delta|/2\).
A telescoping sum through the unitary pulses bounds the change of
the amplitude by \(k h/4\) for \(k\) active labels and departures
of at most \(h\) per label. Both the initial triplet and the
analyser have norm \(1/\sqrt 2\) in that sector. Widen both
ends of the amplitude interval by this amount plus a numerical
allowance of \(10^{-10}\), clip to \([0,1]\), then square.

For the constant angle use half a cell for \(h\). For the
variable-rate test centre the interval at zero and allow different
departures for every owner and every label. Scan zero and 65
geometrically spaced bounds from 0.0001 through 0.5. Report only
the initial string of exclusions. If the true largest departure
falls within the grid, an erroneous lower bound must reject the
first grid point covering it. This argument costs one test. It
requires no monotonicity of the computed scores.

### Why the likelihood test covers all owners' phases

Use the ordinary instrument and the owner's actual receipt count
to forecast plus with probability \(p\). This is a fixed betting
choice. Clip the forecast away from zero and one by \(10^{-12}\).
Let \(q\) be the closest probability to \(p\) in the proposed
interval. For any true probability \(m\) in that interval the
expected factor on one sign is

\[
 m\,p/q+(1-m)(1-p)/(1-q)
 =1+\frac{(m-q)(p-q)}{q(1-q)}\le1.
\]

The inequality holds because projection gives opposite signs to
the two differences, or makes one zero. The [Lean check](Projection.lean)
verifies projection, this inequality and the one-step capital
bound for rational inputs. It does not check the floating-point
calculation or the instrument law.

Condition on the disclosed settings and firing masks. Spindle's
readout uses fresh draws, returns to the same reset on either answer
and leaves later decisions unchanged. The product thus has expectation
at most one. For each stated comparison reject above log 1,000
with numerical margin \(10^{-6}\). Its conditional risk is at most
0.001. A true common angle only needs its own cell to survive.
Different panels and controls reuse observations. Their tests do
not form a single family at that risk.

## Which conclusions survive the checks?

| Sample | Signs | Log test against stop | Common angle |
|---|---:|---:|---|
| Paired, nearby | 337 | 0.48 | Full circle |
| Paired, distant | 496 | −0.31 | Full circle |
| Paired, all homes | 2,058 | 4.66 | Seven intervals including zero |
| Other starts, all homes | 36,828 | 77.75 | 0.4172 to 0.6566 |
| Matched Loom, other starts | 36,828 | 0 | Full circle |

In the last Spindle group even the variable-rate comparison
excludes turns bounded everywhere by 0.04556 radians from zero
modulo a turn. This need only imply movement somewhere in the
sample. A single shared rate is a stronger hypothesis.

An [independent calculation](audit.py) uses the eigensystem of
the declared generator and direct five-mode rotations at zero,
the ordinary rate and the four centres bracketing the retained
interval. It reproduces the stopped score within \(10^{-8}\).
The outer centre scores are 7.174 and 6.977. The inner scores
are 6.868 and 6.770. The cutoff is 6.908 to three decimals.

Three sensitivity checks concern the stopped comparison alone.

* Allow each conditional plus probability a further absolute error
  of up to 0.10. Reproject the forecast. The score is 16.36.
* Subtract the largest possible decreases from reversing 16
  reported signs, with the settings fixed. The score stays
  above threshold even if the altered signs are chosen afterwards.
* Remove the 88 most favourable positive owner contributions,
  or the 38 most favourable positive preparation contributions.
  The remaining score stays above threshold. For any fixed set of
  that many exceptional owners or preparations this worst-case
  score is no larger than the score on the nonexceptional ones.
  This bounds how concentrated the rejection can be.

## 2b · What time does this establish?

These owners can distinguish an active rotation even with no shared
conversion from receipt counts to elapsed time. The sign reports do
not count whole turns. They cover different terminal intervals and
supply no direct rate for a specific earlier transmission. A stable
physical standard for those paths and a common calibration with
ranging remain open.
