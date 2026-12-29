# Can B and W compare the same change of duration?

In the [original radar test](../../particle_identification/joint/pair_line/return_scan/speed/radar/README.md)
W reads an extra delay after a return from X. The change in
turnaround on B's clock is a missing independent comparison.
On the same optical preparation, make the second pulse pass
through B and reach W again, keeping both stations' observations.

## 2a · Protocol before acquisition

Keep the original pilot W, V, K, B, J. Call the science inlet
at W M (32670721) and the other inlet H (32670723).
W alone gets two grants after the optical flight. Its next
two doors are H and V. Start the pilot toward J via V and
launch a second pulse on the following arm. From W, use

```text
32670723 32670744 32670751 32670746 32670741 32670742 B
```

At 32670744 insert zero, one or two local returns before
proceeding to 32670751. Use 32670733 for one and nest a
return through 32670734 for two. Call this setting z.
At J use zero, one or two returns before paying B. Call
this q. Use the weighed X for one. For two pay 32676879
and receive its reply before the visit to X. The order
follows J's doors. The first receipt at B is the outward
pilot from K. Compare the next receipts from J and 32670742.
Expect J first if q < z+1, the other first if q > z+1,
and a tie if q = z+1. Reverse the local priority to test ties.

## 2b · A second comparison at W

B's next two payments go to K and 32670742. Through K the
ordinary science route reaches W at M. Through 32670742 the
next return should visit 32670741, 32670746, 32670751, K,
32670751 again, 32670744 and H, then reach W. This last
continuation takes nine contacts. Check all of them. A report
can affect both departures. Do not assign a hidden projectile
identity on a tie.

Compare three science settings. From J the original path has
twelve contacts. Taking the direct door at 32676871 toward
32676864 saves four. On that shorter path a single return
through 33358336 before M pays W brings the count to ten.
The corresponding continuations from B take eleven, seven
or nine. Let g be the absolute difference of q and z+1.
At W compare the first returning inlet, reversing W priority
independently of B.

* With the shortest path M should always pay first.
* With ten contacts from J the two should tie exactly on a
  B tie. Otherwise M should pay first.
* With the original twelve, H should pay first for g = 0,
  tie for g = 1 and arrive after M for larger g.

Read the first return, since a reply from W can alter later
receipts. Keep complete settled books. Check on both optical
senses and both collars. Divert the optical deposit and remove
the second arm's resident separately. With a single input
remaining at B expect the same M first, from different causes.
Test whether a remote timing comparison survives changing the
continuation without changing either incoming reading at B.

The key comparison is the pair of double ties at (q,z) = (1,0)
and (2,1) on the ten-contact setting. Test what they constrain
about the elapsed time between the B and W reports. Keep
transfer of local rates, impulse from the guides, physical
identity and energy calibration separate.
