# Predicting one birth’s electric reading from another

Two owners read the signed change of electric flux across their birth seam. On each of three Level 202 preparations where the two births survived comparison with a common earlier owner, the two inner heads have covariance **$+e^2/44$**. Each individual head has the same probabilities for $-e,0,+e$, namely $1/4,1/2,1/4$. The joint prediction uses the unforced native seven-slot preparation on the archived service order, conditional on both strict births. The released camera supplies one actual pair of transfers for each aperture. [Full outcome laws and archived readings](current.json) · [Native sign references](camera.json)

## What survives the electric readout

Let $s_i=+1$ if the first named owner of birth $i$ had the double, and $-1$ if that owner had the vacancy. A strict repair leaves two weak singles. The first owner’s outgoing weak charge is equally likely to be zero or $-e$. The signed increment $J_i$ is the owner’s final charge less its initial charge. It equals $s_i e$ on half the native branches and zero on half. Both endpoints read opposite flux changes. Keeping either recorded birth coin gives the same electric probabilities. Two disjoint writes have four local branches apiece and sixteen joint branches at each input orientation. The charge calibration and the write fix all probabilities. [Native charge and link operator](../../../../electric.py) · [Exact matter write](../../../../../../experiments/joined_seam/replay.py)

If $q$ is the agreement probability of the two fair signs, the native sharp detector gives $\mathrm{Cov}(J_1,J_2)=e^2(2q-1)/4$. In the shared-owner orientation $q=6/11$. The joint table below keeps every zero-current branch.

| First head / second head | $-e$ | $0$ | $+e$ |
| --- | ---: | ---: | ---: |
| $-e$ | 3/44 | 1/8 | 5/88 |
| $0$ | 1/8 | 1/4 | 1/8 |
| $+e$ | 5/88 | 1/8 | 3/44 |

An observer receiving $+e$ at the first inner head predicts the second head will read $+e$ with probability $3/11$, $-e$ with probability $5/22$, and zero with probability $1/2$. A zero reading at the first head leaves the unconditioned second-head probabilities intact. A detector retaining only pulse magnitudes reads four equally probable outcomes on all these preparations. The two released weak charges also have four equally probable outcomes. Parking both birth writes leaves both electric heads at zero with certainty. With both writes active this happens with probability $1/4$.

## Paired records on the electric release

The radius-3,000 face camera belongs to `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Each ordered pair below gives the native address offsets, starting at the head that records the signed change. “Address order” puts the smaller address first on each seam. For the shared-owner reading, start at the endpoint of each birth that compared with the common owner. A reversal at just one head reverses the covariance. Independent source signs at the original and cofacial preparations give zero covariance on this instrument. Two controls using the visible extreme-stock mask fix whether the signs agree and give $+e^2/4$ and $-e^2/4$. [Camera sources and address projections](camera.json) · [Proof and complete mask controls](MASK.md)

| Preparations in address order | Two birth links | Predicted covariance in $e^2$ | Archived currents in $e$ |
| --- | --- | ---: | ---: |
| Original | 1597173462→1597173463, 1597173417→1597173422 | 0 | −1, −1 |
| Cofacial | 1597173373→1597173375, 1597173369→1597173374 | 0 | 0, 0 |
| Shared owner 1597173357 | 1597173349→1597173351, 1597173354→1597173365 | +1/44 | +1, 0 |
| Shared owner 1597169946 | 1597169941→1597169949, 1597169969→1597169980 | −1/44 | 0, +1 |
| Shared owner 1597175094 | 1597175061→1597175069, 1597175093→1597175095 | −1/44 | 0, 0 |

The released weak charge and transfer **together identify the incoming stock**. Their difference $Q_{\rm after}-J_i$ is zero for an incoming vacancy and $-e$ for an incoming double. Across all **428** camera births with two returned receipts, the reconstruction agrees with the sealed material guard at **856** ends. In address order, 98 vacancy inputs gave $-e$ and 120 gave zero. For double inputs, 104 gave $+e$ and 106 gave zero. Thus both signs are recovered even in the 226 zero-current births. The original signed two-head readings above check support and orientation on the archive. They do not estimate the predicted covariance from repeated births at either address. These meters compare charge transfers. Converting them into physical momentum, mechanical stress or an active gravitational source would require another calibration.

The executable checks the native four-branch amplitudes, the reciprocal flux records and an independent direct enumeration using the two output weak charges. Passing `--public-electric` also compares all 10,210 camera rows byte for byte with their original offsets in the public electric archive. [Electric replay](current.py) · [Public run manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r3000/manifest.json) · [Face camera](https://ldc.floatingpragma.ai/LSS/data/player-electric/face.json)

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference.current --camera /path/to/face.json --manifest /path/to/manifest.json --verify
python -B -m unittest model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference.test_current
```
