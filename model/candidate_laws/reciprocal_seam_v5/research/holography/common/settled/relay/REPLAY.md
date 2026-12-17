# What the incoming comparison adds

[Main result](README.md) · [Selection](PLAN.md) · [Joined counts](receipt.json) · [Compact examples](examples.npz) · [Selection code](archive.py) · [Independent reconstruction](check.py)

**2a · A control for uniformity.** On the same Level 202 manifest `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`, select a path of $L$ successive comparisons with the same-charge background followed by one final comparison with a single of certified different charge. The first sender finishes. Each receiving home has precisely one appointment left, used to pass the comparison on. The far comparison is last at both ends. Every newly encountered stock is selected by its incoming report at its first contact with the path. For the far charge we use only its own earlier non-single input and recorded electric differences up to that contact.

The single travels through all $L$ comparisons with probability $r=2^{-L}$. If it fails, later background pairs are unchanged. Every preterminal electric change vanishes. At the far comparison, distinguish **ready** (two singles), **stay** (unequal loads and zero change) or **move** (unequal loads and nonzero change). Their exact probabilities are $r,(1-r)/2,(1-r)/2$. The far receiver's incoming partner report distinguishes ready from stay. The terminating loads of the preceding senders predict the same answer, since the single is present at exactly one of the path positions before this last contact.

All readings of the primary signed electric field can be fixed by retaining the zero final change and the fixed earlier and disjoint histories. Ready then has conditional probability $2/(2^L+1)$. The binary entropy slope per increase in its probability is $\ln[(2^L-1)/2]$. This is also the three-outcome slope on a unit transfer from stay to ready before conditioning.

| Length | Eligible panels | Ready | Stay | Move | Conditional odds ready to stay | Entropy slope |
|---|---:|---:|---:|---:|---|---|
| 1 | 73,412 | 36,723 | 18,144 | 18,545 | 2 to 1 | $-\ln2$ |
| 2 | 2,441 | 589 | 920 | 932 | 2 to 3 | $\ln(3/2)$ |
| 3 | 94 | 9 | 39 | 46 | 2 to 7 | $\ln(7/2)$ |

These archive counts use all orientations. At length one 267 entries share at least one home with earlier entries. At fixed length taking only the smaller-index sender of the last comparison leaves a disjoint subfamily in `oriented`. The counts describe one deterministic file. The probabilities are from the fresh sharp law conditional on the specified inputs. They are not sampling error estimates for the archive.

At length three a stay admits three locations of the earlier failure. Their unconditional probabilities are $1/4,1/8,1/16$. The single ready outcome has probability $1/8$. Consequently the logarithm of the exterior count ratio, $\ln3$, gives the wrong slope. This distinguishes the [uniform four-home proof](README.md) from counting all possible histories with the same weight. The [tests](test_relay.py) enumerate the actual v5 outcomes on each selected input class.

**2b · Scope.** All seven opening versions can be reconstructed in 28 views. Respectively 44,415, 1,039 and 31 of the paths have separate markers in every chart. Position here names a receipt origin. A sender's last service and the receiver's following service give the order of a change. Those orderings alone do not supply its proper speed.

## Replay

From the reverse-engineering-reality repository root, with the repository Python environment and RER Lean project, run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.relay
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled
.venv/bin/python -B -m "$m.signal"
.venv/bin/python -B -m "$m.modular"
.venv/bin/python -B -m "$m.pair"
.venv/bin/python -B -m "$m.round_ball"
.venv/bin/python -B -m "$m.lean"
~~~

[Lean replay](lean.py) checks the uniform-word declaration verbatim and the full Tensor and QuantitativeSmallBall proof bodies together with Fork using the available Mathlib modules. It fails on a warning or a dependency on `sorryAx`. No separate build of the complete RER library is claimed.

For an independent full scan, first use the [verified seven-receiver files](../../../receivers/LOADS.md) on the mounted v5 volume. The scan reads the complete staged inputs, one block at a time. It produces no new simulation and writes only to the named temporary directory.

~~~sh
work=$(mktemp -d)
.venv/bin/python -B -m "$m.archive" "$work/panels.npz"
.venv/bin/python -B -m "$m.check" "$work/panels.npz"
~~~

The compressed example package includes every fork and the first 64 selected panels of each path length. For each home it preserves the joined index and 11-byte opening row, three incoming pairs, order fields, terminal load, three signed readings and peer indices. Peers outside the block or overlap use −1. The archive replay verifies the complete record hashes before matching this package. No seed-dependent placement enters selection.
