# What is forced in Loom?

**The OPH premises force the local Lie algebra. The chosen five-level
representation fixes the group acting on the code. Even perfect versions
of the recorded Loom measurements leave the global covering group open.**

[How one port period generates the kernel](PERIOD.md) · [What a whole-sphere sweep can decide](SWEEP.md)

[Gauge paper, four conditions](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L252)
· [Group on the code](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L646)
· [Finite pulse argument](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/ALGEBRA.md)
· [Reader](gauge.py) · [Data](gauge.json) · [Checks](test_loom_gauge.py)

## 1 · The generated response

Take OPH's icosahedral ports, symmetry and interpretation as premises.
The current-algebra theorem requires an injective linear response on the
twelve settings, reversible answers, Lie closure and inner implementation
of the sixty proper turns. The conclusion is
\(\mathfrak{su}(3)\oplus\mathfrak{su}(2)\oplus\mathfrak u(1)\).
The number twelve on its own would allow twelve independent phases.

Here is why [the three-pulse proof](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/ALGEBRA.md) applies on
Loom itself. Choose a home over writes in which it has no read. No swap
can cross this home during such a write, because the first swap already
triggers a read. Its hand therefore sees exactly the three ordered
[port turns](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py) and the commuting clock phase. The
new link acts on a moving hand only. The two opening reports have a
common electric mean. Their difference still has independent Gaussian
innovations, even given the previous links. Consequently the quiet-word
support argument with separated vacancy and double applies unchanged.
The central clock phase can be factored out in the common device frame.

* The three generators on the face \(0,1,5\) have Lie rank twelve.
  The [finite determinant test](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/algebra.py) gives
  a full-rank four-write word in each local ordering. All their
  brackets remain traceless and block diagonal.
* In the fixed OPH frame the twelve \(iH_p=i(P_p-Q_p)\) have Gram
  eigenvalues \(10,2,2/5\) on subspaces of dimensions \(1,6,5\).
  They span the entire twelve-dimensional space of traceless skew
  matrices on the two blocks. Their exponentials are reversible.
  Opposite-port products implement the fivefold turns by conjugation
  and generate the required action on port labels.
* This is the **generated reversible response** of one home in the
  supported family. A single write supplies three strengths. The
  neighbour receives the opposite angle. Rotating a cell can change
  the schedule. Resets are irreversible. The theorem does not grant
  twelve independent simultaneous knobs or free control of the noise.

The connected group on the code is therefore
\[
 G=S(U(3)\times U(2))
  \simeq (SU(3)\times SU(2)\times U(1))/\mathbb Z_6 .
\]
The representation supplies more information than the abstract
Lie algebra. Loom uses that same representation on its links. Its
Wilson energy and charge embedding are [explicit choices](ACTION.md).

## 2a · Can the recorded signs resolve those directions?

We repeated [the four-write test](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/RESPONSES.md) on
the eight Loom settlements. This is supplementary to the original plan.
Use the forecast window up to write 24, from opening or reset to the
next sign. Keep every path lasting at least five writes. All such paths
in this sample cross a link on the last write. Their first four writes
give twelve quiet local pulses. Through the rest of each path include
the actual ordered comparisons, the inferred link at each crossing
and the scheduled phase. Rebuild the conditional sign probabilities
using only opening contrasts and the transaction words. The tests match
each endpoint probability to the [independent decoder](reader.py)
and verify the derivatives by symmetric differences.

Let \(x\) be the model's hand after the first four writes and \(y\)
the analyser pulled back to that cut. The hypothetical common change
\[
 p(a)=|y^\dagger\exp(i\sum_p a_p H_p)x|^2
\]
has twelve derivatives per sign. Stack them, weighted by
\(1/\sqrt{p(0)(1-p(0))}\). Compare with a change just before the final
measurement, when five directions are invisible to these analysers.
Select everything before scoring the actual sign outcomes.

| Panel | Signs | Rank at cut / final | Least singular value at cut | Least log gain over 12 phase erasures | Least over 24 shifts |
|---|---:|---:|---:|---:|---:|
| 80 homes | 143 | 12 / 7 | 1.47 | 8.63 | −0.32 |
| 320 homes | 965 | 12 / 7 | 4.25 | 45.97 | 4.20 |
| 320 without longest | 728 | 12 / 7 | 3.65 | 39.58 | 3.10 |

An erasure independently randomizes one port phase per path and
integrates it out. Shifts are plus and minus one unit in each
design singular direction. The scores are in nats. The 80-home panel
slightly favours one shifted alternative. The rank is a property of
the conditional model evaluated at the recorded settings. The signs
test specific alternatives. No additional pulse was delivered, and
these comparisons do not exclude all other models of the signs.
These are subsets of [the same observations](RESULTS.md).

## 2b · What common comparisons cannot decide

Map a lifted triple by
\(\Psi(A,B,z)=\mathrm{diag}(z^2 A,z^{-3} B)\).
Multiplication by any power of
\((e^{-2\pi i/3}I_3,-I_2,e^{i\pi/3})\)
changes neither block, exactly. Conversely equality to the identity
requires \(z^6=1\) and fixes both blocks of the lift. This proves the
six-element kernel.

There is a useful consequence **for the entire Loom record law**.
Lift each initial link and each update to the product group. Every
lift projects to the same five-level operation. With common detector
draws this gives the same comparator reports, transfers, transported
hands, opening loop traces, electric readings, resets and journal
entries at the next write. Induction gives the same deliveries at
every stop. The same holds after dividing out any subgroup of that
kernel. Thus these measurements agree exactly for the product group
and its order-two, order-three and order-six quotients acting through
this code. A loop trace in the chosen representation cannot resolve
those lifts. A comparison sensitive to additional representations,
line operators or allowed winding sectors would be needed to choose
a global form by observation.

The data do resolve a [circulating response](BALANCE.md) and
[changes beyond pure rephasing](READER.md). The gauge paper's quiet
three-loop count, continuum refinement and identification of matter
representations remain separate questions. The [entropy result](CUT.md)
checks a different implication on the same transactions.
