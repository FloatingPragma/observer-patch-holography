# Does moving one job change the echo?

**2a and 2b · Yes, X can tell which buyer worked.** Two runs pay for the same four jobs except for moving the last one to a different buyer. In the first comparison the apparent difference in return date is already present at launch. On a later call two payments reach X separately in one run and together in the other. The change survives a reversal of receiving priority. It establishes a change in local traffic. Inferring a change of range or gravity from it would require a calibration that accounts for this traffic.

## Which event starts the clock?

X (32670723) and Y (32670744) are neighbours outside the six buyers. Each counts incoming payments. X calls a run of consecutive incoming payments an intake. Its own outgoing payments separate those groups. We compare both the actual receipt carrying a reply and the first receipt in its group. X can identify that group retrospectively. Only the actual receipt delivers the mark.

Using the [threshold convention](../../../../../../../../../../common_readings/dispatch/REORDER.md), find the first Y receipt that reports at least eight X credits. Then find X's first receipt reporting at least that Y count. With an 18-unit pulse at Y the records give

| Fourth job | X sent at | Y received at | Return group at X | First X credit in group | Reply credit at X, ordinary / reversed priority |
|---|---:|---:|---:|---:|---:|
| 33358340 | 10 | 8 | 9 | 11 | 11 / 11 |
| 33363974 | 11 | 8 | 10 | 12 | 13 / 12 |

In both rows the outgoing payment was X's **fourth direct payment to Y**. Measured from that actual issue, the first credit in the return group is one later in both cases. That equality holds on all 216 releases, including the controls. It says nothing about the duration between payments or how long X waited for the chance to send.

## Can this instrument ever distinguish the gaps?

We matched direct payments by direction and ordinal on both books. For every X payment to Y we found the first Y payment back after Y received it, when there was one. Four of 416 comparisons across the two work allocations differed in the count to the start of the return group. All four were the same call on two mountings and two priorities. We found this case by searching the records.

The full books include 1,468 direct issues from X, of which 136 have no later direct reply before settlement. At pulse 26 the first order has eight completed calls and the second only seven. The comparison of gaps includes only calls completed in both runs.

With a pulse of 31 at Y, Y receives X's **eighth** direct payment at Y20 and responds at Y21 in both runs. X has already received 17 payments from Y and three from 32670726. Now watch X’s next entries.

| Fourth job | X sent at | What X records after sending | Start of reply group | Actual reply, ordinary / reversed |
|---|---:|---|---:|---:|
| 33358340 | 23 | Issues to 32670726, receives from 32670726, issues to 33358340, receives from Y | 25 | 25 / 25 |
| 33363974 | 22 | Receives from 32670726 and Y in one intake | 23 | 24 / 23 |

In the second row the payment at X23 under ordinary priority carries only Y19. The return at X24 carries Y21. Counting through the actual receipt gives **two credits in both runs** at ordinary priority. Counting to the beginning of the group gives two versus one. The two records identify exactly what a calibration would need to explain.

**A third observer can check the distinction.** At pulse 31, observer 32670726 receives its eighth payment from X before making its fourth payment to X exactly when the count to the start of the group is two. The order reverses for a count of one. This holds in 48 comparisons including controls. It fails as a universal rule. At pulse 29 the first order below gives the earlier receipt but a count of one. At pulse 30 the second order gives the later receipt but a count of two.

## Preparation and controls

Start the [four workers and six buyers](../README.md) at optical setting (0,2), with one unit each, and X and Y with one each. Other stocks and all masks are zero. The [opening doors](read.py) and buyer contacts are supplied. X and Y are the registered pair from launch. This is a separate preparation from the long correlation run.

1. Grant NNNNPWWPPW or NNPNWWNPPW, clearing the workers after each grant. Reserve the first four buyer deposits and retire the remaining six to the collector. In both arms N and W have identical contact codes for a given priority, with five credits at N and three at W. The orders were chosen for this match. Equality of contact codes supplies no claim of equal elapsed time.
2. Have each funded buyer make one payment to its worker. Retire that payment. The three common jobs are at 32676864, 33360896 and 33358338. The fourth is at 33358340 or 33363974. N and W finish at credits five and four. X and Y still have no entries. No buyer retains a surplus.
3. Supply Y with 16 through 32 extra units in separate trials. Let the whole collar run freely until quiet. Repeat with every incoming priority reversed. No further grants or service permissions enter the echo.

At 18 and 31 we also retired the four deposits without any work, or paid for two more payments per funded buyer to complete a three-door cycle. Both controls erase the reported contrast. In the restoration control a payment from 33358340 can reach X before release. We keep that entry. For all readings we number X's first incoming payment from Y as one and subtract any earlier credit from its local dates.

With the three common jobs fixed, omit either candidate fourth job or fund both. The contrast follows whether **33358340** worked. Turning 33363974 alone makes no difference to the reported gaps. This is conditional on the other three jobs. Retiring all four also gives the first row. The two alternatives change how the buyers will respond to a later pulse. A universal dependence on total work would miss this comparison.

## Evidence

Run `python3 -IBS read.py` here. The [independent replay](read.py) checks every issue and receipt, both stamp histories, 1,332 completed direct returns and all controls against [the archive](echoes.json.gz). With the reference dependencies `python3 -IB acquire.py` repeats the [native trials](acquire.py). Both bounded Level 202 collars agree on every book and stamp. Three outer contact lists differ on unused doors. The trials are finite checks of a designed apparatus. Pulse 18 was selected by a local calculation before native acquisition. We added the pulse 31 controls after finding the eighth call in the first 176 releases.
