# Can a phase reading show that a charge stayed whole?

**Yes, if the reader can compare only the opening and the next link value.**
Observers 1 and 3 can ask a yes-or-no question that needs no charge scale.
They use the answer in private to turn a phase, erase it, then ask if the pair
still gives its formation answer. In the exact simulation the return probability
falls from one to zero. On this apparatus any drop forces one product to
carry the entire charge and its partner to carry zero. A quarter and three
quarters can give the very same drop if the reader can make one extra query.

[Plan](DESIGN.md) · [Circuit replay](replay.mjs) · [All comparisons](readings.json)
· [Checks](test_original_flag.py) · [Lean implications](OriginalFlag.lean)
· [Independent assessment](../REVIEW_20261212.md)
· [Can repeated questions distinguish the readers?](REPEATED.md)

## One comparison, three settings

Take the [Collider memory experiment](../../row_04/released_memory/README.md)
on the complete Level 1 sphere. Use its first two **address-ordered** contacts.
Observer 1 had a double, 3 a vacancy. The reference trial uses 10 and 11.
25 and 66 also formed a pair and are outside both preparations. Both ends
can check their enrolment, the matched event and the signs of the link
readings. Each reads opening, formation, booked turns and return in that
order on its own record. There is no elapsed-time inference.

Use fresh coherent copies with the field parked during the test. Ask
“Has the link kept its opening value?” Give the yes part one quarter turn
per pulse on a temporary pointer. Undo the comparison after each pulse.
The return reader undoes the birth and asks the blank question, recording
both answers. In a control an outsider keeps a copy of the first flag.
These are exact simulated probabilities with the [declared c1 apparatus](../../../SPEC.md#declared-construction).
The archived sharp observations supply the contacts. They contain no such pulses.

| Responses in parent units | Return at 0, 1, 2 pulses | At 2 if copied | At 2 using a peer | At 2 using an exchange |
| --- | --- | ---: | ---: | ---: |
| 0 and 1, either order | 1, ½, 0 | ½ | 0 | 0 |
| ¼ and ¾ | 1, 1, 1 | 1 | 0 | 0 |
| ½ and ½ | 1, 1, 1 | 1 | 1 | 1 |
| −1 and 2 | 1, 1, 1 | 1 | 0 | 0 |

The first row includes the registered writer. The others change only its
electric assignment on this sector. The columns using an extra reading
change the instrument as well. They do not reproduce the original *flag*
with a fractional assignment. They reproduce the return probabilities
for a different question.

## What follows from a drop

Write the two weak charges relative to vacancy as $u,v$, with $u+v=D$
the initial double charge. The two orders of one strict write give signed
seam changes $x,y=u,v$ at the former vacancy and $-v,-u$ at the other
end. In each orientation let $d=x+y$. This uses the charge balance and
[unit-gain implication](../../premises/choice_ledgers/README.md), with
no choice of $u/v$. It assumes a common response on every occurrence of
each stock. It would fail with additional unreported current.

Allow a binary flag of the opening and closing numbers alone. Give it no
stock label, order, collar, scale, sign convention or other reference.
Require the **answer itself** to survive common recoding $z↦az+b$ for
every real $a≠0$. Subtracting the opening gives a function $F$ of just
the change. Any two nonzero changes are related by such a recoding, so
$F$ must agree on them. The original equality test has this invariance.
Invariance of the final return rate alone would be weaker.

Let $p$ be the total weight of the flagged words. The returned amplitude
after $k$ pulses is $(1-p)+p(-i)^k$ up to the phase convention.
Indeed the pointer is reset and the return comparison projects onto the
same normalized birth column. Each word contributes its squared modulus
times its phase. A copied answer removes the cross terms. Thus the
three probabilities are $1$, $1-2p(1-p)$ and $(1-2p)^2$, with
$(1-p)^2+p^2$ after copying. The signed amplitudes of the four written
words are $+1/2,-1/2,+1/2,-1/2$. Both orders have weight $1/2$.

A strict drop at two pulses means that both flag answers occur. Exactly one
of $x,y$ is zero. The other equals $d≠0$. This works for **every real
split**, even with unequal positive order weights, and without dividing
by an externally assigned electron charge. For equal weights and ideal
comparisons, an incoherent mixture of different fixed splits returns at
two pulses with probability exactly the weight of non-endpoint splits.
Apply this last statement to the original equality flag and nonzero
totals. An unresolved offset, a noisy coincidence test or uncontrolled
loss of coherence would require a separate calibration.

Lean checks the affine reduction, the squared-overlap implication
(`whole_of_drop`), and the peer counterexample (`reference_echo`,
`quarter_counterfeit`). The circuit identity above and the mapping
of words to readings are separate from those lemmas. The existing
[transport calculation](../catalogue_echo/README.md) extends the
endpoint assignment through quiet service and whole exchanges of the
isolated products. For several such pairs the sharp net count is an
integer by addition. This statement is restricted to the same vacancies
and weak products. It does not rule out a colour crossing, an uncalibrated
background or a different carrier.

## How the additional query changes the conclusion

* **Peer.** Retain one completed signed change $r$ of 10–11 in the same
  units. Compare $|x|$ with $|r|$ for equality. This works for either
  sharp answer, with both coins included. At nonzero total, unequal
  shares have unequal magnitudes, so exactly one matches. The peer record
  is external to the coherent target. Its magnitude supplies a scale.
* **Same seam.** Store the first change privately. Exchange the written
  stocks once and compare its magnitude with the magnitude **from the
  original opening** after the exchange. Mark the smaller first value.
  Undo the exchange and erase the private copy. The blank is left alone.
  On every written word the two exchanges restore the stocks and the
  link, so the comparison acts diagonally. The replay evaluates that
  diagonal action term by term. The private magnitude comparison is an
  added operation. Even this single pair can distinguish unequal positive
  shares and produce the drop.

Both controls are invariant under a common change of units including
sign reversal. They show why a nontrivial qubit or a dark return alone
cannot fix the charge. Half and half has identical changes on both
orders. All three instruments then return with certainty.

## Which premise was supplied?

The [construction paper](../../../../../../paper/executable_observer_construction.tex#L1360-L1385)
writes the two link values before defining the readers.
[The initial Collider comparator](https://github.com/muellerberndt/large-defect-collider/blob/176728b/docs/LSS/work-bay.js#L151-L169)
was a separate quantum memory test, but it postdates the
[electric assignment](https://github.com/FloatingPragma/observer-patch-holography/commit/161baf823).
[The later compiler](https://github.com/muellerberndt/large-defect-collider/blob/302fcc355616a25ffb8643dbdbe7f60d5a7d4871/docs/LSS/bay-census.js#L99-L106)
requires one unchanged and one shifted word before it runs.
The [completion theorem](../../../../../../docs/AXIOM_REFERENCE.md#repair-laws-and-conditional-selection)
does not prescribe the retained algebra or this measuring operation.

The replay therefore builds **every** strict column from the four kernel
terms without that guard. Only the registered case is also run through the
admitted instrument. The code uses the actual pointer circuits and journal
readout, ignoring the returned ideal two-dimensional gate. Responses in
raw units are $-k,k-12$ for $k=-12,…,24$, parent $-12$. One native third is
four raw units. The grid contains both endpoints, halves and opposite
signs, in both orientations and at openings 0 and 17. Two further tests
per orientation have zero total, with equal or opposite changes. Keys in
the receipt give the amplitude signs, then the blank and four written
flag bits. Identical matrices share one execution. Both recorded outcomes
are checked to sum to one.

The drop is measured in the simulation and the implication closes on
this sector. The deployed writer already fixes a zero charge. Under the
[choice test](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#the-forced-or-chosen-test)
the missing independent premise is a reason the unreferenced first
comparison must respond on this particular electric link. Imposing that
drop to choose a writer would select the requested charge in another form.
**Local Partial, expected 🚧.**

## Replay

Release `20261203-electric-seams-v1`, Level 1, seed 2026120113. Manifest
SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The replay pins the previous sphere receipt, WebAssembly and reader sources.
Use Node with [Collider](https://github.com/muellerberndt/large-defect-collider/tree/302fcc355616a25ffb8643dbdbe7f60d5a7d4871)
beside this repository. An optional second argument to the script is the
release's `observations/level1` directory for both archive hash checks.

```sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/original_flag
node "$p/replay.mjs" ../large-defect-collider | cmp - "$p/readings.json"
python3 -m pytest -q "$p"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$p/OriginalFlag.lean")
```
