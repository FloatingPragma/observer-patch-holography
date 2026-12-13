# A private colour answer survives the encounter

**One, two or three moving markers can carry the same private answer through every registered contact.** At any chosen stop each marker gives the right local sign in the preparation basis. The location reports reproduce the [neutral passage experiment](../rest_reference/passage.json), even through the collision. A control copies an internal colour while leaving every location probability unchanged. The observers detect the copy by multiplying their signs.

[Readings](polarized.json) · [Calculation](polarized.py) · [Checks](test_polarized.py) · [Original one-marker test](SCOPE.md)

## The same 200 observers

Use the [Level 4 guide](../rest_reference/step.md#which-reports-are-compared), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The priorities and contacts are archival. The launches are simulated follow-ups. Each holder counts its own continuing records including waits. Five counts make one sweep. Keep the exterior fixed and the faces parked.

Replace each vacancy in the neutral passage by colour 1. Replace each upper by the same unit vector u in colours 2 and 3. Prepare the same spatial amplitudes including the supplied inverse alignment. All 200 active holders now read +1 in thirds. Set all 199 internal electric readings to zero. Use the [existing exterior writes and 68 held singles](../rest_reference/step.json). At each endpoint add a held lower and a held colour. Route three units from 4174 to 4162 and one from 4169 to 4174. Route three from 175 to 172 and one from 173 to 175. The endpoint exports each rise by two. The resulting 68 held lowers and four held colours balance all 5,120 holders.

For zero path flux these 72 held singles are minimal among the available single charges +1, −3 and zero. Deleting the path edges leaves components containing 178, six groups of three, and two groups of two active colours. A component containing n such colours needs at least ceil(n/3) lowers and 3 ceil(n/3) − n extra colours at that minimum. Allowing internal flux would change the constraint.

## Why all the position tests transfer

Write S for a set of k marker positions. Insert k colours from the two-dimensional answer space in increasing position order on S, with colour 1 elsewhere. For a **symmetric** internal vector v denote this encoding by J(S,v). The ordinary polarized preparation uses v = u to the tensor power k. Different S have orthogonal encodings. For each enrolled exchange T,

    T J(S,v) = J(TS,v).

Every exchanged pair has equal charge, so there is no electric write. A single marker changes place with the background. Two adjacent markers exchange their internal factors, fixing v by symmetry. Hence a registered visit and any product of visits act exactly as in the neutral upper and vacancy comparison on positions, leaving v unchanged. The same identity holds for the inverse preparation and terminal alignment gates. This proves the claim at **every matched stop**, including stops before an analyser. No separation of the supports is required.

It also proves the transfer for any symmetric internal vector of dimension k+1. The [integer checks](test_polarized.py) compare every placement on six holders and the complete symmetric basis with the native exchanges. An antisymmetric pair would acquire the opposite exchange sign. A common colour rotation commutes with each swap, so rotating the background, payload and local readers together preserves every report probability. This covariance assumes one calibrated colour chart. It does not establish a transport rule between independently rotated holders.

## What the receivers measure

At a separate terminal stop on each fresh copy distinguish colour 1 from its orthogonal plane. Each marked holder measures in the agreed basis of that plane. The observers can report positions and signs together. For a private choice of either basis word, or either sum or difference, all k replies in the matching basis equal the sender's answer. Count every attempt. Missing or extra markers fail. For a general prepared u the matching joint distribution is a product of its single-marker probabilities, independent of the position reports. Preparing k equal factors is supplied. No duplication of an unknown input is required of the dynamics.

Take incident offset .7 in the [passage calculation](../rest_reference/passage.py). At count 380 perform the same terminal alignment. For three reports in order require the first two within four links and the rightmost at least ten links beyond the second. For two reports require a gap of at least ten. The rates below include all trials of the normalized ordered launch. No claim about which incoming member reaches which outgoing position enters the test.

| Target with one incident marker | Geometry and correct answer | Same after an unread copy |
|---|---:|---:|
| One marker | .99910749 | .49955374 |
| Compact pair | .99830719 | .49915360 |
| Two separately prepared singles | .00273366 | .00136683 |

These are consequences of the neutral rates and the identity above. The receipt uses the specified rows directly. It does not simulate an independent set of 200-colour histories. Both the position shifts and all compactness probabilities transfer. The alignment exposures lie outside the free count.

## Two copies that the position reports miss

* **Identical signs.** Prepare all k answers in the same private X sign, the sum or difference of colours 2 and 3. Allow an extra apparatus to retain only the parity of the number of 3s, recording no positions. Ignoring the parity outcome gives the equal mixture of doing nothing and reversing every X sign. The replies still agree with each other, but the sender's sign is now recovered only half the time.
* **One encoded sign.** On separate copies supply the symmetric superposition of all 2s and all 3s with relative sign ± and equal weights. This is a distinct preparation. Each marked holder measures X. The product of the k signs is the private sign with certainty. An unread record of the common colour, with no address left behind, gives a mixture of the two strings. The product now agrees only half the time. For k ≥ 2 even the individual X marginals stay exactly fair. Only the joint reading sees the difference.

Each intervention preserves the symmetric space and leaves every position reading unchanged even after further encounters. A device recording which holder had which colour need not do so. The listed rates use the private X sign test in either protocol. The two cases predict a difference of .5 in unconditional accuracy, so absolute errors below .25 on each accuracy separate them. The numerical passage rates inherit the accuracy of the underlying simulation.

This extends the identity part of the [scoped OW-04 result](SCOPE.md) to a common polarization on the encounter guide. The symmetric information persists even on failed compactness trials. Keeping an independently labelled incident particle separate from a labelled target, proving a permanently compact pair and determining a breakup energy would require additional comparisons.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -W error -m "$m.polarized"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_polarized"
~~~
