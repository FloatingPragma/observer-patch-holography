# Where were the clocks on the Level 202 field chart?

**OpenWave 27 stays open.** On the three-face chart used for the electric pulse and remote work comparison, two of 14 reporting owners recorded their own terminal hands. Neither end of the birth nor the remote work receiver recorded one. The two acquired hands use different local routes, charts and trials. No native measurement links a pulse's emission and reception to those hands. [Raw row deposit](field-clock-endpoints.json) · [Electric pulse, work and controls](../row_30/COLLECTIVE_RESPONSE.md)

| Observer | Local terminal comparison | Recorded exposures in units of π/6 |
| --- | --- | --- |
| 1557806150, birth endpoint | Lost exclusive sibling reservation | — |
| 1557806151, neutral birth endpoint | Passive formed partner | — |
| 1557806856 | Peer 1557806859, chart 30, trial 7 | 97, 181 |
| 1557806887 | Peer 1557806884, chart 31, trial 36 | 98, 182 |
| 1557806886, work receiver | Lost exclusive sibling reservation | — |

The two peers hold incoming material comparison copies. Neither records a local hand for that exchange. Each pair of exposure numbers comes from raw and inverse-chart detector preparations. Comparing 97 with 98 across these different trials would compare instrument settings. The port-zero hand used to resolve field cadence in the pulse experiment was separately driven once per field update on fresh copies. The exact field detector and the replayed independent kernel resolve the work response, including its onset at update 3. Replacing the neutral birth stock with a vacancy leaves the entire field and remote work history equal on this quiet chart. The source-local double test can still tell the preparations apart. These controls resolve an electric signal and its prepared occupancy. They give no metric bounds in proper seconds or angles. [Clock calibration](../../clocks/UNITS.md) · [Independent kernel replay](../row_30/check_collective_kernel.mjs)

For redshift, two observers must compare the emission and reception rates of the same independently identified pulse train using their own calibrated clocks. For Shapiro delay one observer may compare round trips under matched geometry and controlled turnaround, using the same proper hand at launch and return. Bending needs a physical bearing comparison on the delivered signal with loss counted separately. On the static metric branch of the OPH theorem, the same measured source and calibrated geometry can predict those records before a direct instrument resolves their changes. The stationarity and stress premises, a common metric reconstruction and identification of the null-signal reader remain open on this chart. [Metric inference and older source controls](README.md) · [Official criterion and M10 decision](https://github.com/openwave-labs/openwave/blob/3b8e70c20af310738568c9a94ff2d75aff651dab/MODELS.md#L463)

## Reproduce the bounded archive read

The mounted and tracked radius-7,904 manifests have the same SHA-256, `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The reader checks the manifest identity, sizes, indexed addresses and reporting mask, then reads the 14 individual rows. An independent HTTP range read agreed byte-for-byte on all 14 rows, using inclusive offsets `48 * archive_row` through `48 * archive_row + 47`. [Field chart wiring](../row_30/collective-wiring.json) · [Run manifest](../../runs/level202-r7904/manifest.json) · [Public material range source](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r7904/material/rows.u8)

```sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B model/candidate_laws/reciprocal_seam/openwave/row_27/field_clock_endpoints.py \
  "$archive/level202-r7904" --verify
```
