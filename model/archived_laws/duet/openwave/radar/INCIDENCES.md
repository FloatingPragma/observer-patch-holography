# Do the two ends of a contact give the same turn?

**Yes on this controlled L0 comparison.** Each home identifies all
three incident turn types from two detector probabilities. A third
probability checks their composition. The two ends agree on every
one of the thirty contacts. The local decoder permits repeated
types and disagreement across a contact. The [free releases](REGISTRATION.md)
alone left live alternatives on 9–18 and 14–19.

[Native replay and predictions](incidences.py) · [Calibration](../frames/AXES.md)
· [Four marked homes](TETRAHEDRON.md)

## 2a · Three settings, twenty detectors

On the [contact map recovered from visits](FORCED.md) take the
following three cycles in the given direction, closing each back
to its first home.

| Initial load | Homes in order |
|---|---|
| Vacancy | 0, 1, 2, 3, 4 |
| Vacancy | 10, 11, 12, 13, 14 |
| Double | 5, 15, 6, 16, 7, 17, 8, 18, 9, 19 |

The ten remaining contacts pair each double with one vacancy.
The graph search selects this decomposition without seeing the
turn types. Supply blank seams, $e_4$ at every home and reserve
3.5 throughout. These are new preparations on the same law.

Give the cycle edges successive schedule numbers **0, 1, 0, 1, 2**,
repeated twice on the decagon. Each home has two different numbers.
The schedule numbers are independent of the unknown physical
settings on the contacts.

* In panel $r=0,1,2$ skip all edges numbered $r$. In increasing
  order of the remaining numbers give each retained contact five
  approved load comparisons. The earlier home along the cycle
  has the locally positive setting. Equal loads give quiet turns
  with no payment.
* Finally cancel all ten pairs across their remaining links.
  Choose the positive local setting on the double. The two hands
  exchange. At each home record phase tag 4 or its complement.
  Use the tag at the partner to read the original holder.
* Supply these opportunities, repeating through approval. Retain
  all waits and work and phase answers. Each ready answer counts
  one local tick, even if the partner waits. Each home has six
  approved comparisons in two panels and eleven in the third.
  Those counts order the experiment. They give lower bounds on
  local ticks.

The checker evaluates conditional probabilities on the law.
There is no selection of a rare string of approvals. The offers
and the closing settings are controlled. No free lottery is claimed.

## 1 · Why the detector reads each original hand

All hands stay upper until cancellation. On that sector readiness
and waiting are scalar at fixed price. Every active pair has
joint approval probability $\exp[(\gamma-3.5)/8]>0$ on each
attempt. The turn at one end is the inverse of the turn at the
other. The strict sign multiplies the entire incoming pair by −1.
All seams are blank on entry. Thus an approved comparison on
each contact gives the same polarization for any preceding retry
record. The program sums all 225 approved work and phase branches
at each strict meeting and checks both marginals against the native
comparison.

Each cancellation leaves two singles with reserve 4. At most two
disjoint edges of a pentagon belong to the matching, so the final
seams give no further face payment. Work and load balance and face
stability are checked on all panels. Five rounds of the supplied
neighbour delivery procedure suffice to collect all records.
These delivery rounds do not measure elapsed time.

## 2b · Read the assignments independently

Supply just the three calibrated positive matrices and their
inverses, the common launch column $x$ and detector row $y$ from
[the four earlier tables](../frames/FREE.md). Call the types
A, B and C in calibration order on contacts 0–1, 0–4 and 0–6.
Allow each home all 27 triples of incident types. Nothing in this
list forces an even distribution of types or agreement with
the other end.

At each home use **only the two six-approval panels**. If $a$ is
the proposed active type, $b$ the type at cancellation, $s$
the sign of the quiet setting at this end and $t$ the sign of
the final setting, the measured probability should be

$$
  \tfrac12(1+y H_b^t H_a^{5s} x).
$$

The two numbers use different active contacts and the same final
one. Over all triples at all homes, the minimum maximum-component
distance between distinct predictions is about **.03081098**.
An independent calculation from the [upper projectors](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py)
certifies a lower bound of .03081. For each final sign it checks
all 351 pairs of triples with 160-bit ball arithmetic. It uses
$U_p^n=I+(e^{-in\pi/6}-1)Q_p$ on the doublet, with one incoming
and one outgoing cycle edge. Both six-approval columns of the
calibrated table agree with that calculation to $3\,10^{-10}$.
Thus
absolute error at most .015 per probability suffices for unique
decoding with the exact calibration. For a possible sampling test,
20,873 independent preparations per panel would give simultaneous
coverage of 60 probabilities at least 99% by
$120\exp(-2\times20873\times.015^2)<.01$. There is no independence
requirement between the twenty readings in one experiment. The
calculated tables do not claim that sample.

### The held setting and changed contacts

With both quiet contacts active, predict the product of both five-turn
matrices in schedule order before the final turn. The decoder
checks all 20 held probabilities to absolute tolerance $3\,10^{-10}$.
Reversing the order changes them by up to .744336. At error .015
on each side, 17 of the 20 gaps exceed .03. Homes 6, 7 and 8
remain unresolved at that precision.

The 60 independent local assignments give one of each type at
each home, opposite senses of the same type across each contact,
and exactly the map selected by the 96 training releases. Test
the two single-contact competitors by replacing **only** the
specified contact's B by C in the executable and replaying all
panels with the original decoder.

| Contact changed | Original holder | Reader | Omitted layer | Original tag-4 probability | Changed |
|---|---:|---:|---:|---:|---:|
| 9–18 | 18 | 13 | 1 | .888244 | .276393 |
| 14–19 | 14 | 19 | 0 | .548806 | .297501 |

In each case just the two ends of the changed contact change
their assignments. This demonstrates sensitivity to the competing
rules on the controlled preparation. It does not change the
likelihood ordering on the separate free archive.

The alphabet, sign conventions, shared frame, opening rays,
rank-one readout and persistence of the contact rule between
preparations are supplied. The comparison identifies which
calibrated response is used on each end within that model.
An arbitrary input-dependent detector or a new frame on each
journey would require a separate calibration. It supplies no
proof of angular momentum or twelve freely reversible commands.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.incidences
~~~
