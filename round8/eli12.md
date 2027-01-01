# Wait — what did we actually find?

## Start with a triangle you already know

3, 4, 5. A right triangle: 3² + 4² = 5².

There are infinitely many of these "Pythagorean triples" with whole-number sides. We found a surprising link between all of them and some deep, famous math. Here is the story.

## A family tree of right triangles

In 1934 Berggren found a neat trick. Start with 3-4-5. Three simple recipes turn one triangle into three bigger ones. Do it again: 9. Keep going forever. You get *every* "primitive" right triangle — whole-number sides, no common factor — exactly once. Every triangle is a unique path down from 3-4-5, like a family tree where everyone has three children.

## The surprise: a sum that forgets the tree

Give each triangle a weight: 1 divided by its longest side raised to a power. Add over the whole tree. Think of the power as a dial; turn it up and the sum settles. You would guess the settling point depends on the branching — around 0.62. Wrong: it is exactly 1.

Bigger surprise: the sum turns into a recipe built **only from primes**. Primes like 5, 13, 17, 29 (one more than a multiple of 4) can be the long side; 3, 7, 11 can never. The tree sum rearranges into a product over those primes. Branching is the costume; prime arithmetic is the body. Counting descendants shows how fast a family grows; a DNA test shows who they really are. The formula is the DNA test.

## Why 1/(2π) shows up

Count triangles whose longest side is at most X. You get about X/(2π) of them, roughly 16 per 100. Where does π come from? A circle. Divide 3-4-5 by 5 and (3/5, 4/5) sits right on the circle of radius 1. Every primitive triple is a special grid point on a circle, so counting triangles is counting dots on circles. Circles bring π; 2π is the distance around a unit circle.

## The area: a magic fraction

Weight each triangle by its area instead. The areas are 6, 30, 60, 84, … and

    1/6² + 1/30² + 1/60² + 1/84² + … = 1/34

Endless messy sum, exact fraction **1/34**. Next come 1437/1859138 and more. Why cool? The same sum matches a different kind of sum from a symmetry pattern called B₂, where even values are always clean fractions. At another setting it gives 0.53134…, a constant found in 1962 by another route (about 0.531√X triangles have area at most X). Two roads meet at one number: a checksum.

## Class groups as hidden characters

Whole numbers factor one way: 6 = 2 × 3. Some number systems do not: with a + b√−5, 6 factors two ways. The "class group" is a small finite group measuring how badly factorization fails; its size is the "class number". We showed the triangle sum works in any such world and splits into one piece per "character" of that class group — like a chord splitting into pure tones. The loud overall size ignores the class number; it hides in the quiet details. We checked class numbers 1, 2, 3.

## The Riemann zeros, at half scale

The most famous weighted infinite sum is 1 + 1/2ˢ + 1/3ˢ + …, the Riemann zeta function. Its zeros are a mystery; the Riemann Hypothesis guesses they all sit halfway through the picture. Because our triangle formula has that zeta function at double scale on the bottom, its blow-up points sit at exactly *half* the zeros' positions. Those points control the wobble in the triangle count: a smooth X/(2π) plus a ripple whose frequencies are the half-scale zeros. This does **not** prove the Riemann Hypothesis. It says the same thing in triangle language.

## What is it actually good for?

- **Machine-checked proofs.** Lean is a computer proof checker that rejects any step that is not airtight. The main formula has been verified there with no gaps.
- **Testing software.** Exact values like 1/34 are receipts for programs that compute these sums. If a program prints something else, it has a bug.
- **Teaching.** One lesson can walk from 3-4-5 to primes, circles, hidden groups, and Riemann zeros.
- **What it is not:** it does not break encryption or factor big numbers fast. Walking this tree to find factors is an old method in a costume, and slow. It is not a proof of the Riemann Hypothesis either. The work is hand-derived and checked numerically; the main theorem is machine-checked, but not yet peer-reviewed.

## The one thing to remember

A child's triangle grew into a family tree that turned out to be a dictionary. The same small thing reads as primes, circles, hidden symmetry groups, and half-scale Riemann zeros — and clean numbers like 1/34 fall out. It is a well-drawn map, not a revolution, and it does not crack codes. But it is a genuinely charming corner of math.
