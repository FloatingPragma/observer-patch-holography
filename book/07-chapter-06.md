# 6. Why Isn't Agreeing With Your Neighbors Enough?

Give Alice, Bob and Charlie a coin each and put them in three separate rooms. Each of them looks at their own coin and sees heads or tails. Nobody can see anybody else's.

They are allowed to meet in the corridor two at a time. When a pair meets they compare coins and write down one word: **same**, if the two coins match, or **different**, if they do not. The only restriction is that the pair must not write down which way either coin is facing. What gets recorded is the relation between two coins, which is the only thing either of them could check together.

Three meetings happen. Alice and Bob meet, and record different. Bob and Charlie meet, and record different. Charlie and Alice meet, and record different.

Set the coins.

Suppose Alice's is heads. Bob's has to be tails, because they recorded different. Charlie's has to be heads, because Bob and Charlie recorded different. And Charlie and Alice recorded different, so Charlie's has to be tails. That contradicts the step before.

Try the other branch. Suppose Alice's is tails. Bob's is heads, Charlie's is tails, and Charlie and Alice are both tails, having recorded that they differ.

That is all the branches there are. There are eight ways to set three coins. Every one of them contradicts at least one of the three records.

The obvious response is that somebody is wrong. Three coins have three faces. Records that no arrangement of faces can satisfy are records with a mistake in them, so the thing to do is find out whose. Look again at what the eight cases ruled out. Not the three records by themselves: the three records together with the assumption that there were three settled faces for them to be records of. The check kills the pair. It does not say which half to drop.

Nobody lied. No coin was misread. Each of the three meetings produced a record that is perfectly satisfiable on its own. Any two of the three can be satisfied together without the slightest difficulty. It is the third one that has nowhere to go. Which of the three you call the third one is your choice, because they are symmetric and none of them is the culprit.

There is nothing the three of them can do about it. They can meet in pairs for the rest of their lives. Every meeting will confirm what the previous meeting found. No pairwise comparison anywhere in the arrangement contains the information that the three records are jointly impossible, because that information is not held by any pair. The three of them can go on being individually correct indefinitely.

Chapter five put a third person in the room and left the three of them agreeing. This is the bill.

The trap is older than the corridor. In 1785 the Marquis de Condorcet published an essay on applying analysis to decisions reached by majority vote, and buried in it is an observation about committees.

Take three people and three options. The first person ranks them A, B, C. The second ranks them B, C, A. The third ranks them C, A, B. Ask the committee to choose between A and B, and A wins by two votes to one. Ask it to choose between B and C, and B wins two to one. Ask it to choose between C and A, and C wins two to one.

Every one of those votes is a real majority. Nobody was manipulated, nobody abstained, and each vote can be repeated as often as you like with the same result. There is no winner, and there is no winner in a way that no amount of further voting will fix, because the information that the three results are jointly impossible is not present in any of them.

Condorcet's committee was the first warning that pairwise agreement is a weaker thing than it sounds. Local data can be flawless, checkable and reproducible, and refuse to be assembled into anything. The voting version has no arithmetic attached to it that helps much. The version with coins comes with arithmetic.

## "Same same but different" as arithmetic

The coin argument is short enough to check by hand, but doing things by hand doesn't scale very well here. Twelve people generate sixty-six possible pairings. What is needed is a way of computing the answer.

Write **0** for same and **1** for different.

Then chain two records together. If Alice and Bob are the same, and Bob and Charlie are the same, Alice and Charlie are the same: 0 and 0 give 0. If Alice and Bob are the same and Bob and Charlie differ, then Alice and Charlie differ: 0 and 1 give 1. And if Alice and Bob differ and Bob and Charlie differ, then Alice and Charlie are back to being the same, because two flips return you to where you started: 1 and 1 give 0.

Ordinary addition says one plus one is two. Here there is no two, because there are only two states in the world being described. The count that matters is whether the number of flips is even or odd. So one plus one is zero.

This is called **arithmetic modulo 2**. It is the arithmetic of light switches: flick the switch twice and the room is as you found it. It is the arithmetic of turning a sock inside out. Every fact in it fits on two lines, the whole of what the coins require.

Take the three records again. Different, different, different: 1, 1, 1. Add them. One and one is zero, and zero and one is one.

The three records around the loop sum to 1.

For the coins to be settable at all, that sum has to be 0, because going all the way around the loop returns you to Alice's own coin, and Alice's coin does not differ from itself. An odd number of flips around a closed path is a demand that something be different from itself. The coins cannot arrange that.

Eight cases checked by hand, replaced by adding three ones.

## Loops

The picture generalizes as soon as it is drawn.

Put a dot for each observer and a line between two dots whenever those two have compared records. A collection of dots and lines like that is a **graph**, one of the few pieces of mathematics that looks exactly like the thing it is about. The dots are called vertices, the lines edges, and two dots joined by a line are neighbors.

Walk along the edges from dot to dot and you have a **path**. Come back to the dot you started from without retracing your steps and you have a **cycle**. The triangle of Alice, Bob and Charlie is the smallest cycle there is.

Every edge carries a record, 0 or 1. Every cycle therefore carries a total, which is the sum of the records around it, computed in the arithmetic that has no two in it. The quantity you pick up by going all the way around a loop and arriving back where you started is called the **holonomy** of that loop.

The condition on the whole arrangement fits in one sentence.

**A consistent global assignment exists exactly when every cycle has holonomy zero.**

One direction of that is the coin argument again: if the coins can be set, then walking around any loop and coming home must find the coin you left, so the flips have to cancel.

The other direction is constructive: Suppose every loop sums to zero. Pick any dot and set its coin however you like. Walk outward. Every time you cross an edge you know whether to keep the value or flip it, because the edge says same or different, so every dot you can reach gets a value. The only way this can go wrong is if two different routes to the same dot disagree. Two routes to the same dot form a loop. Every loop sums to zero. So they cannot disagree. The assignment is forced, everywhere, from one free choice at the start.

A route through the dots that reaches all of them without ever closing a loop is called a **spanning tree**, the skeleton of that construction. For any connected graph, a spanning tree has exactly one edge fewer than it has dots. Every remaining edge, the ones the tree did not use, closes exactly one independent loop when you put it back.

Which gives you the count of conditions, from nothing but arithmetic. Take the number of edges, subtract the number of dots, add one. That is how many independent loops the graph has, and therefore how many separate sums have to come out zero. The triangle has three edges and three dots: three minus three plus one is one. One loop, one condition, and it failed.

## Ascending and descending

Roger Penrose went to the International Congress of Mathematicians in Amsterdam in 1954, where there was an exhibition of prints by M. C. Escher, and came away preoccupied. He and his father Lionel, a psychiatrist, spent some time afterward constructing figures that behave locally like ordinary drawings and cannot be assembled into an object, and published them in the *British Journal of Psychology* in 1958. One of them was a staircase.

Every flight goes up. Take any corner of the drawing, cover the rest, and there is nothing to object to: a step, then another step, each one higher than the last. Follow all four flights around and you arrive back at the landing you started from, having climbed the whole way.

The Penroses sent a copy to Escher, who put the staircase into a lithograph in March 1960 and populated it with a file of monks trudging around the roof of a monastery forever.

The staircase is the coin problem drawn. Each edge of the loop carries a record, in this case "up," every local record is fine, and the sum around the loop is not zero. What is impossible is not any of the steps. It is the closing.

## A magnet that cannot decide

Physics met this in the 1950s and gave it a name.

A magnet is many small magnetic moments, each able to point one of two ways, each pushing its neighbors around. In an antiferromagnet, every pair wants to be opposite: if this one points up, the one beside it should point down. On a square grid that is easy to arrange: the result is the tidy alternating pattern of a chessboard.

Put the same rule on a triangular grid and it comes apart at the first triangle. Set the first moment up and the second down, which satisfies that pair. The third has to be opposite to both. There is no third direction. Whatever it does, one of its two bonds is unhappy, with no principle available to say which one.

Gregory Wannier worked out the consequences for a whole triangular lattice in 1950 and found something unexpected: the system keeps a finite amount of disorder as the temperature goes to absolute zero. Ordinarily, cooling something to zero freezes it into its one best arrangement. Here there is no one best arrangement, only an enormous number of equally good ones. The system goes on having a choice after the energy has been taken away.

Gerard Toulouse gave the phenomenon its name in 1977, while working on spin glasses, and gave it the same test the coins gave it. Go around a closed loop of bonds and multiply out what each one demands. If the loop comes back consistent, the region can settle. If it does not, the loop is **frustrated**. No arrangement of the moments inside it satisfies every bond, however long you wait.

Frustration is the coin problem in a material, and a measurable one. It changes the heat capacity, it shows up in neutron scattering, and it is the reason a class of magnets never orders properly no matter how carefully they are cooled. The obstruction lives in the loops, exactly where the arithmetic said it would.

## Twelve little observers

The triangle is small enough to be dismissed as a puzzle. So take a small universe built for teaching, large enough to have loops worth the name and small enough to check every state of it.

Twelve observers, each with its own little piece of the arrangement, which we will call a **patch**. Take a twenty-sided die if you have one, or picture a solid with twenty triangular faces. It is called an icosahedron. Wire the observers together as its corners, so that each observer has exactly five neighbors and there are thirty edges in all. Each edge is an overlap in chapter four's sense: two observers with something they can both check, and no way to reach each other except by checking it. Alice and Bob's overlap was the stretch of Barcelona street they could both see. Here it is one comparison, which is as small as an overlap can get and still be one. Twelve corners, thirty edges. The count above says the graph has thirty minus twelve plus one, which is nineteen independent loops, so nineteen conditions have to hold at once for the thing to be settable.

Each observer holds one of two possible answers, just as with a coin. One answer of this kind is called a **bit**. That is four thousand and ninety-six arrangements. Flipping all twelve at once changes no comparison anywhere, so there are two thousand and forty-eight distinct states.

Each of the thirty overlaps holds a record of the kind the corridor produced: same or different, the relation between two bits and nothing about either one. The thirty used here are a set whose nineteen loop sums all come out zero, so by the argument above the bits can satisfy them.

Two thousand and forty-eight is a number you can exhaust. So exhaust it.

First the machine needs a move. The one used here is the spanning tree of two sections ago, run as a procedure: take eleven of the thirty edges, enough to reach all twelve observers without closing a loop, and root them at one observer. An observer repairs by copying its parent's bit through the record on the edge between them. That is the whole move. The remaining nineteen edges are never repaired against. They are the conditions being checked.

This is a demonstration. Chapter nine will work out a rule for settling disagreements under four plain demands, and chapter ten builds a separate model, the repair law of this book, in which neighbors hand on units and records across a whole sphere. The twelve dots here are twelve complete observers for the purposes of the exercise. Later the same pattern of connections will help us understand the workings of a single observer.

It also stops. Repairs run outward from the root. An observer that has just been fixed can be unsettled again if its parent changes later, but its parent sits nearer the root, and nothing unsettles the root at all, so agreement sets from the root outward and every run runs out of work. A run can only stop when every observer agrees with its parent, and with the root pinned that leaves exactly one assignment.

Start in every one of the two thousand and forty-eight states and repair until nothing is left to do. That is one **run**: one starting state, one order of working through the observers, carried to a stop. Do it in sixteen different orders. Sixteen schedules apiece, which for observers with no shared clock, no leader and no queue are sixteen different worlds as far as anyone inside can tell. Counted over every state, the machine has eleven thousand two hundred and sixty-four repairs available to it.

Two thousand and forty-eight states, sixteen schedules apiece, and eleven thousand two hundred and sixty-four repairs is not a sample of the states. It is all of them. Nothing here rests on a well-chosen starting configuration, because there was no choosing: every configuration this universe admits was started, and each was run in sixteen orders. The orders nobody ran are covered by an argument, the one two paragraphs back: every run stops, and a run can stop only where every observer agrees with its parent.

Two results come out. The first is the boring one that has to be true before the second means anything.

Exactly one of the two thousand and forty-eight states is globally consistent. That one is arithmetic. The spanning tree argument already settled it: the nineteen loop sums are zero, so fix one observer's bit and every other bit is forced, which leaves one free choice, two assignments, and one distinct state once the all-over flip is divided out.

The second result is the machine's. Every single run lands on that state. Every starting point, every one of the sixteen schedules. The answer does not depend on who went first. This machine's indifference is bought by the score, which falls whichever order you work in. Whether a repair rule has to behave that way in general is chapter ten's subject. The leftover at the end is zero, which is to say the observers end up in complete agreement and no observer's position decided it.

## One edge

Flip a single edge, one of the nineteen the tree did not use. Change one record, out of thirty, from same to different. Change nothing else. Every observer has five neighbors, every overlap works, and the machine is untouched.

Some loop now sums to 1. How many of the nineteen do depends on which nineteen you drew, since there is more than one way to pick them. What the choice does not affect is that they no longer all close.

Of the two thousand and forty-eight states, the number that are globally consistent is zero. There is no way to set twelve bits that satisfies all thirty records. No amount of repair produces one, because the obstruction is a property of the loops rather than of the bits.

What happens instead is the interesting part. The machine does not thrash, fail to halt, or give different answers on different days. It converges, exactly as before, from every one of the two thousand and forty-eight starting states and under every one of the sixteen schedules, onto one terminal arrangement.

That arrangement has a leftover of exactly one.

Every repair the observers can perform has been performed. Every disagreement that could be pushed somewhere else has been pushed somewhere else. And when the pushing stops, one unit of disagreement sits in the system. It cannot be removed by working harder, it cannot be removed by choosing a better order, and it cannot be pushed off the edge of the world, because a system of twelve observers wired into a closed surface has no edge to push it off.

You can move it. Grow the tree from a different root, or through different edges, and it sits somewhere else. What you cannot do is get rid of it. The total is one wherever it happens to be sitting.

## The leftover

Look at what that leftover does.

It has a definite quantity, exactly one, not approximately one and not one on average. It has a location, in the sense that the loops carrying holonomy tell you where it is. It survives every process the world can apply to it. It is not a property of any single observer, because every observer is behaving correctly and repairing whatever it finds. And it is not a property of any pair, because every pair is satisfiable and always was.

It is a property of the way the whole thing is wired. It is as real as anything else in the arrangement, in the only sense of real that has been available since chapter four: it is what survives comparison between every point of view.

A conserved quantity, indivisible, located, indifferent to how you approach it, that no amount of local work will destroy.

The word for that costs twenty-two more chapters to earn. It names something that observers follow through their records, which a wiring diagram cannot supply, so it stays unsaid.

## The order of the meetings

Alice, Bob and Charlie met in a corridor, two at a time, and the account above knows which meetings happened before which. The twelve observers ran sixteen schedules. Calling them schedules is a claim that there is an order to run things in. Every one of those sentences assumed that comparisons are events, that events happen one after another, and that there is a fact about which.

Take that away.

Three observers with no clock, no shared present, and no way of telling a neighbor who has gone quiet from one that has stopped existing.

They have to agree anyway.