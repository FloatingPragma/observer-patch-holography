# Does the comparison work on separate sharp releases?

**2a · Yes.** The five sharp launch settings reproduce all 84 joint
charge probabilities at five stops for each of the four exterior
fields. A single bank with two of each colour gives a different
answer. After four lists with offset zero, home 1557806851 sees
the lower on 47.649% of the balanced launches. The [signed
comparison](README.md) gives 53.043%. The percentages are
simulated event probabilities. They have no sampling uncertainty
until a finite number of trials is specified.

[Registration and settings](PLAN.md) · [Collider adapter](collider.mjs) ·
[Collider table](collider.json) · [Sharp launches](replay.py) ·
[Independent calculation](charge.py) · [Nine individual rates](replay.json) ·
[Checks](test_replay.py)

## What is compared

The [archived contacts](../../../openwave/baryons/GUIDE.md)
supply the priority order. Rebuild the list after removing the
last home. Enrol only the consecutive pairs. All nine observers
count from release, waits included. Four matched records make
one list. After 1, 2, 3, 4 or 8 lists on separate copies, each
observer reports whether its charge is negative. The three
yes answers form the joint outcome. Keep every attempt. These
are follow-ups with prepared electric links and stocks.

For each offset use its registered lower layout. Ask the
[Collider](https://github.com/muellerberndt/large-defect-collider/blob/bdc6d678ede93b2f9f143dc8f764bf515510fa3f/docs/LSS/v5-release.js)
for the full two-name columns for all ordered pairs and fluxes
−9 through 9. The primary comparison has no private mark and
leaves each word unchanged. At release, exchanging across one
cut leaves all other electric readings fixed. Within a matching
these generators commute. Multiply the active columns once and
pay every other link once with the equal-name column at that
flux. Sum amplitudes only at identical full words. Each launch
setting averages over distinct orders **after** squaring. There
are 215 orders across the five settings, repeated at four offsets.

The independent calculation exponentiates each whole matching
on the five singlets at all 84 layouts. It uses the [colour
frame](../../../openwave/row_13/embedding.py) and the [release
law](../../../SPEC.md#release-and-detection). For every matching
at each offset the lifted Collider map stays in this subspace.
The Frobenius discrepancies for leakage and for the compressed
map against the direct exponential are each below $10^{-11}$.
The checks also compare the singlet projector to its exact
rational form. All 1,680 joint probabilities from the signed
comparison and the uniform singlet agree to $10^{-10}$. Stored
marginals use billionths. Their signed sum can differ by up to
28 billionths from rounding alone.

On offset one, remove just the prices of the waiting links at
the first matching of each list. The nine individual charge
probabilities agree after one list, when the omitted phase was
common to the entire launch. After eight lists a difference
exceeds .025. This tests the spectator prices with the same
charge readers.

**2b · Scope.** The names and priority ranks are registered in
the seven receivers' opening records. The terminal charges
belong to the nine observers in the fresh experiment. The
calculation does not locate a particle in three spatial
directions or assign a duration to a list.

## Replay

From the repository root set `OPH_LDC_ROOT` to the checkout at
`bdc6d678ede93b2f9f143dc8f764bf515510fa3f`. The adapter checks
both Javascript files by SHA-256 after newline normalization.
Use the pinned Python dependencies, Node 22 and one BLAS thread.

```sh
python -m model.candidate_laws.reciprocal_seam_v5.research.holography.singlet_clock.replay
python -B -m pytest -q -W error --runxfail -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/singlet_clock
```

The live table test uses the sibling Collider when available.
The other tests run from the recorded columns.
