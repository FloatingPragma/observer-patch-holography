# Can a material comparison predict the electric charge?

**It predicts every one of the 598 archived transfers, including the magnitudes.** At a vacant receiver it gives +e/3 for each of three possible colour letters, zero for the upper weak letter and −e for the lower. The independent archive check finds all five inputs and all 25 ordered pairs of single inputs on the held exchanges. The material calculation also predicts all twelve regional readings on the prepared pairs. This fixes the electric reading of each single relative to a vacancy on this instrument. [Test design](DESIGN.md) · [Comparison](comparison.json) · [Independent audit](audit.md)

Why stop short of full credit? The electric code supplies its own table. A family of material comparisons predicts the table, but other comparisons pass the same weak calibration and give different answers. The missing implication is that the physical electrode has to use a member of the first family for a reason independent of the calibrated table. OW-12 remains locally Partial. The [published test](https://github.com/openwave-labs/openwave/blob/main/MODELS.md) accepts a different mechanism for the fractional reading.

## Two observers compare a stock

Take a fresh copy of a target and an independent reference. Compare an idle history to a full booked exchange. Each owner keeps its return and both ends of the seam retain any flux change. The difference between the plus and minus probabilities at a balanced recombination equals the real overlap. For two sharp letters this is one when they match, zero otherwise. Different letters already leave orthogonal material. Identical letters leave the link unchanged. This double-arm reader is commissioned. The [native reader](instrument.mjs) first takes only the returned letters and amplitudes, then checks the flux on every branch.

Subtract the comparison with a lower weak reference from the comparison with an independent colour tip. There are two ways to obtain the latter. One can take a held single conditioned outside the two strict products. On the recovered source, one can also take a tip from a different copy of the [six-tip singlet](../../row_13/recovered_constituents/README.md). Tracing the other five tips gives equal diagonal weights and zero cross terms in every case. Comparing two independent such tips gives a fringe of 1/3. Taking the other tip of the **same** pair gives −1, and taking a different pair of the same singlet gives zero. Independence is experimentally consequential.

With a single positive and a single negative reference, both normalized, the weak response −1 saturates the possible negative contrast. Thus the negative reference is entirely lower and the positive one has no lower component. The upper null excludes upper weight. Equal readings on every colour now divide a single unit over three letters. For a double we sum its two weak readings. Directly swapping a whole double with a single would give zero and is a different test. All 153 branches of the 147 material columns conserve the resulting additive comparison and agree with the deployed electric changes.

## Why the normalization survives more routes

Use ordered full exchanges, including returns through intermediate observers. In each history the signal position receives another input position. Delete the signal position from the resulting permutation by joining its predecessor to its successor. Call this comparison on the other holders the bypass. On a tree, at fixed entrance and exit letters, every link increment is determined by summing the transfers on one side. A spectator reading includes the full electric record.

For fixed input letters of the other holders, only **one** input signal can return the same letter to its own position. It has to equal the incoming letter. In that matrix entry the remaining outputs and all tree link changes are precisely those of the bypass. Thus the sum over the five diagonal entries equals the bypass operator, entry by entry on the other holders. This is valid before taking any common reference expectation and extends by linearity to correlated references, signed ensembles and coherent sums with fixed coefficients. The signal must be independent of that reference. Equal bypass readings on the two settings force zero total response. The weak calibration and equal colour responses then force 3q = e. A bound z on the bypass mismatch, d on each colour error and w on each weak error gives |3q − e| ≤ z + 3d + 2w. [Integer implication in Lean](Routes.lean)

On the Level 1 path 37–9–11–10–13, all 96 permutations that move the signal and every four-holder input gave the equality, including all signed increments, in 60,000 nonzero diagonal columns. Two **three-exchange** routes with different bypasses meet the same weak calibration with zero colour. On the cycle 17–14–32–70–29–17, two nine-exchange routes agree on the material bypass but one writes a −4 raw circulation on its matching term and loses the fringe. Both controls return zero colour. The rule requires agreement of the recorded bypass, beyond matching the contact count. [Route test](paths.py) · [Results](paths.json)

For comparison, in the [continuous exchange prototype](../../../../../experiments/joined_seam/PROGRAM_TURN.md), one fresh rank-one return at exposure s has eigenvalue one along the programme and exp(−is/2) cos(s/2) in four orthogonal directions. Its determinant is exp(−2is) cos⁴(s/2), independent of the ray. For any ordering, bases or subdivision of the contacts, the determinant phase on an invertible return depends only on total exposure. Equal exposure makes the relative polar unitary special unitary. A unitary on an input-independent successful branch is a particular case. This calculation neither assumes orthogonal banks nor identifies that commissioned clock with a released electric current. It does not extend the formula for independent rank-one returns to a reused entangled programme.

## Facing electrodes and recovered groups

The [archive replay](measure.py) reconstructs the sealed sharp preparation, then predicts each arrival minus departure. The seed replay is available to the experimenter. The two original material openings by themselves cannot predict these readings. The weak unit comes from separate vacancy–double services. Neither observer had performed the commissioned interference test in the archive.

| Response used to predict the electrode | Wrong among 67 vacant receivers | Wrong among 531 occupied receivers |
| --- | ---: | ---: |
| Independent material comparison | 0 | 0 |
| Replace colour by 0, 1/6 or 1 unit, each | 37 | 252 |
| Use only one colour as reference | 37 | 332 |
| Move predictions to the next gate | 35 | 396 |

On each of two complete-sphere backgrounds, select the three pairs from odd exchange and find each common neighbour. Two tips plus the centre give u = 2q and d = 2q − 1 in weak units. The three squared regional readings sum to N = u² + 2d² = 2/3 on the neutral grouping and P = 2u² + d² = 1 on the charged grouping. Thus P − N = 4q − 1 fixes q. The overall mean square 5/18 by itself also permits q = 1/6. These are moments of the same regional readings. There is no scattering or independent parton measurement here.

Release `20261203-electric-seams-v1`. [Manifest digests and both comparisons](comparison.json) · [Native strict transfer on the same pairs](../../../particles/standard_model/quark_flavour/README.md) · [Which joint response is unique?](../../../particles/standard_model/quark_identity/README.md)

From the RER root, set ARCHIVE to the release observations directory in [the run guide](../../../RUNS.md). The Collider checkout is a sibling, or pass its root with --ldc to the first command.

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_12.exchange_meter
.venv/bin/python -B -m "$m.measure" --archive "$ARCHIVE"
.venv/bin/python -B -m "$m.paths" --archive "$ARCHIVE"
(cd Lean && lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_12/exchange_meter/Routes.lean)
```
