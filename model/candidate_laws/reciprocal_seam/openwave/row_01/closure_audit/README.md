# Row 1 audit on Reciprocal Seam

**Disposition: HOLD for full credit.** A detector can read an electromagnetic phase winding of the released material by making a reversible exchange with it. At the outer detector, the winding disappears if the intervening gateway executes its native completed quiet operation. An addressed relay restores the winding at that same detector. The charge reading follows the reach of the active detector. The tested records do not establish an enclosed spatial charge. The public M10 criterion requires an indivisible topological electric unit. [Official criterion and status](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#simplest-test-per-criterion)

## Observer records

The two original Level 202 birth observers, 1597149965 and 1597149967, have one strict contact at rank 1. The calibrated weak comparison places one negative stock at one address and a neutral stock at the other. Both heralds have probability one half. The active-receiver comparison uses each herald on matched replicas. The partner keeps its stock. This changes neither total charge nor either initial sharp reading. The two detector addresses, 1597149957 and 1597149959, come from the reciprocal Level 202 contacts of ranks 3 and 33. The fresh experiment uses neutral reference singles at the intermediate and far ports and an added two-path pointer. The return operations and readout are commissioned. The observer does not use the herald as a detector setting.

| Compare the receiver's pointer at release | Degree across the full \(6\pi\) turn, charged core | Neutral core | Prepared colour third |
| --- | ---: | ---: | ---: |
| Near active detector | \(-3\) | 0 | \(+1\) |
| Far detector, native quiet service on the first link | 0 | 0 | 0 |
| Same far detector, with commanded material relay | \(-3\) | 0 | \(+1\) |
| Parked detector | 0 | 0 | 0 |

The degree counts one full turn for each \(e/3\) on the calibrated group cycle. The supplied sharp \(-e/2\) reference changes real sign from \(+1\) to \(-1\) across the same settings and its response is not a closed curve. The two weak states and the colour state use exactly the same readout schedule. The third-charge preparation is a readout control, not a daughter of the native strict birth. [Design](DESIGN.md) · [Pointer counts, route and digests](result.json)

### Finite implication and limitation

The twelve charge-weighted port generators give a common generator \(Q\). The compiler uses ordered products of their seven-level rotations. It checks the weak block against the separately calibrated \(\pi/6\) words and the composed operation against the matrix exponential. A commutator bound limits the error of the unitary product to 0.09671 in amplitude. The largest computed error is 0.00538. Each quadrature uses 65,536 simulated draws per setting and branch. Under independent draws the simultaneous 99% quadrature error bound is 0.01981. Adding compiler, count and polygon discretization errors places the reconstructed closed ideal curves within a tube that misses zero. The winding is the degree of this calibration loop, not a spatial circulation. The material factors on each route return to their original addresses. The largest calculated failure of the exact initial-product projection is below \(2.11\times10^{-5}\). No pointer sample is dropped on account of that projection.

In the ideal calibrated echo, conjugating the receiver's turn by reversible exchanges places the turn on the stock whose register the path brings to the detector. With no first-hop relay, that is the intermediate neutral reference, regardless of the source herald. The native quiet operation is the identity on this equal-single sector, including with a retained reference. Thus all far pointer probabilities are identical in the two source arms on this route. The different winding observed with the addressed relay uses a different operation at the first hop. This rules out inferring contour-invariant charge from the active echo on this construction. [Exact quiet-return check](../../row_02/herald.py) · [Detector contraction and independent route check](measure.py)

An independent comparison over all 49 primary input columns gives whole-charge steps. The same sharp-load histories and total charge admit fractional steps under the quiet-swap alternative. The additive meter excludes two sharp half charges, while the separate second-moment test shows why an equal-mean delocalized whole unit gives different records. These are results on the primary and held readout domains. Neither ties the degree to a spatial index of released material. [Primary transfer proof](../PRIMARY_CHARGE_TRANSPORT.md) · [Half-charge discriminator](../crossing_charge/README.md)

## Reproduce the evidence

The executable small-sphere replay checks the native isolating rim and paired local records. The two appointed Level 202 replays use the verified material files for the same build. The LDC contour comparison provides an independent aperture with deliberately added signed writes. Its transported strip is a sensitivity control with a different source. No contact or outcome from that control is included in the charge echo.

Run from the RER checkout, using the project Python environment. Set $MATERIAL to the authenticated Level 202 material directory. The final historical collider control also requires its original science checkout at $ARCHIVED_LDC.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.closure_audit.measure --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.isolated_pair --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.coasting "$MATERIAL" --verify
python -B "$ARCHIVED_LDC/science/contour_endpoint_transport.py" "$MATERIAL" --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.primary_charge_transport --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.crossing_charge.second_moment --verify
~~~
