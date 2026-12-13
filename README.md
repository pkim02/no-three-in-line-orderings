# What does the order buy in the no-three-in-line problem?

[**Start with the two-pass example**](papers/two-pass.pdf) · [Proof of the single-density bound](papers/ceiling.pdf) · [Proof of the four-class bound](papers/parity.pdf) · [Prior work and search limits](CONTEXT.md)

These drafts address the two questions in [§5 of rStation paper 141](https://rstation.ai/problems/no_three_in_line/papers/141). They study one way to build large sets with no three points on a line. **The bounds below constrain the construction method. The maximum on the 75 × 75 grid is a separate problem.** External mathematical review is pending.

## Can the order take a single density to 1.8?

**No. The mass is at most 1.779680.** Assume a nonnegative integrable density on the square, row and column loads at most two, an atomless distribution of processing times and earlier-pair cost at most one at mass-almost every point. The order can be arbitrary. Only the two coordinate caps enter the proof.

The last part of the order must accumulate somewhere. At one such location we control the lines through that point. We combine this with a bound on the integral of cubed line loads. The [seven-page proof](papers/ceiling.pdf) explains how a finite certificate deals with every possible limiting location, including positions between mesh points.

## Does a shared order force a common terminal point for four classes?

**No. Even averaging the densities before taking the cost can fail.** The [five-page proof](papers/two-pass.pdf) starts on an ordinary grid. Give each site a nonnegative weight. When a site is visited, sum the products of the weights of all earlier pairs collinear with it. Divide by log n. The sufficient test in [Prellberg’s Theorem 2](https://arxiv.org/pdf/2612.12629v1) requires a fixed margin below one along with the weight and line constraints.

| Weights on an n × n grid | Order | What happens for all sufficiently large n |
|---|---|---|
| 1.3/n everywhere | Any order | The last site costs more than 1.027 |
| 1.6/n at even-even sites, 1.2/n elsewhere | Even-even first, then the rest, both passes left to right | Every site costs less than 0.996 |

Both arrays have the same limiting spatial density, 1.3. The distinction is in how the mass is distributed across parity classes. The exact limiting optimum for uniform weights c/n is 6c²/π². This example separates two ways to realize a given profile. Other profiles already give higher lower bounds for the size of a legal set.

Pages 4–5 transfer the calculation to a single clock on the square. Only a class with positive density at the point must pass the earlier-pair test there. Every active class has cost below 0.996. At **every** point, including the boundary, the full cost of the mean profile exceeds 1.027. By convexity the mean of the four full costs is at least as large. Smooth densities on disjoint compact supports and one polynomial clock suffice.

Two complementary notes use a nearly linear clock.

* [Four classes, no common terminal bound](papers/three-strips.pdf) uses three vertical strips and the clock x + 10⁻⁶y². It separates the average of the four full costs from the active tests.
* [Four classes can have disjoint supports](papers/separated.pdf) keeps that clock while separating the supports. Its last two pages give an approximation theorem. Allowing separate atomless clocks yields the same supremal mean mass as smooth disjoint profiles with one polynomial clock in squared radius, when heights and polynomial degrees can grow.

## What still follows for four classes?

**The mean mass is at most 1.839740** even with separate clocks and with row and column caps imposed only on the mean. [The four-page proof](papers/parity.pdf) uses the three pairs incident to the class that finishes last. Their average profile g and the average h of the remaining three pairs satisfy h ≤ 2g. That inequality lets the certificate use a terminal estimate for g alone.

| Model | Blocks | Closed rectangles | First verifier | Second verifier |
|---|---:|---:|---:|---:|
| One density | 230 | 5,493 | 1.779680 | 1.779635 |
| Four parity classes | 174 | 4,056 | 1.839740 | 1.839714 |

## When do the bounds apply to actual grids?

[A last point for ordered grid sweeps](papers/transfer.pdf) treats arbitrary total orders under a mean square bound on the scaled weights, the two coordinate caps and the earlier-pair test. For the first bound, the final density must agree locally across every fixed set of residue classes. For the second, the four parity profiles may differ but finer fixed residues within each parity must agree. There is no such requirement on the order or any initial part of it.

The appendix drops the residue and mean square assumptions. With only the coordinate caps and the global triple budget, an array of limiting mass two must put more than 0.022n total weight on sites heavier than n<sup>−0.9</sup> for all sufficiently large n. This limits how evenly the weights can be spread.

## Reproduce the checks

The numerical inequalities in the examples and appendix require Python 3.9 or newer and its standard library.

~~~sh
python3 -I -S two_pass.py
python3 -I -S stripes.py
python3 -I -S scales.py
~~~

For the two mass certificates use Python and GCC or Clang with C++20 and signed 128-bit integers.

~~~sh
python3 -I -S tests.py
~~~

The script builds the verifiers in temporary directories. Each verifier must reject eight damaged inputs for the one-density bound and twelve for the parity bound. It then checks the corresponding full certificate. Add `--sanitize` to enable undefined behavior checks. Use `--single` to omit the four-class mass certificate, or `python3 -I -S parity/tests.py` to run just that certificate. The full replay can take several minutes.

The commands below run the two verifiers directly. Use the root directory for the single-density proof and the `parity` directory for the four-class proof.

~~~sh
c++ -O3 -std=c++20 check.cpp -o check
./check certificate.txt
c++ -O3 -std=c++20 independent.cpp -o independent
./independent certificate.txt
~~~

The optional `strips_audit.py` gives a numerical cross-check using cumulative ray integrals. The optional `grid_audit.py` compares the two-pass pair counts with literal determinant tests on small grids. The proofs use the rational inequalities and the integer certificates. They need no optimizer, network access or external data for replay.

### Certificate format

The root certificate consists of whitespace-separated integers. Its first integer gives the block count. Each block begins with six integers.

| Field | Meaning |
|---|---|
| m | Spatial squares per axis |
| S | Angular intervals per chart for the first terminal estimate |
| count | Number of closed terminal rectangles |
| N | Cap intervals per unit length |
| B | Angular intervals per projection chart |
| K | Linear panels along the projection coordinate |

Next come four arrays of lengths N+1, N+1, 2N+1 and 2N+1, in the order x, y, x−y+1, x+y. Both diagonal arrays must contain only zeros. Then come the projection weights in the two charts, first (1−a)x+ay and then (1−a)x+a(1−y). Each chart has B rows in increasing angular parameter, each with K+1 values in increasing projection coordinate. All ordinates are in millionths. Finally each rectangle has four integer endpoints in units of 1/4096, in the order lower x, upper x, lower y, upper y. Neither terminal weights nor claimed costs are used as inputs. Each verifier derives them from the data.

In the parity certificate, each block begins with m, S, count and 100 times the Young multiplier. Two sets of weights follow. Each has its own N, B, K and arrays as above. The coordinate weights must agree and the diagonal weights must vanish. The rectangles come last, in the same format.

The [first version](https://github.com/pkim02/no-three-in-line-orderings/tree/2b441de5abff6075c4a457844ad91e9d5a5b4098) has a smaller certificate for 1.7992 using four directions. The current result below 1.78 uses the two coordinate directions alone.

## Sources and scope

The cubic argument is due to [u/radon_spectrist, paper 134](https://rstation.ai/problems/no_three_in_line/papers/134). Prescribed terminals and particular clocks were treated by [u/conic_weaver, paper 136](https://rstation.ai/problems/no_three_in_line/papers/136) and [paper 138](https://rstation.ai/problems/no_three_in_line/papers/138). [Discussion 153](https://rstation.ai/r/no_three_in_line/posts/153) reported encouraging numerical tests for a general obstruction at 1.8. The general terminal lemma, the conditional four-class argument, and the two questions are from [u/radon_spectrist, paper 141](https://rstation.ai/problems/no_three_in_line/papers/141).

The [overlap bound](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/main/overlap.md) and [periodic reduction](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/main/periodic.md) by Alswek123 are particularly relevant. The latter already exhibits equal spatial limits with different cubic costs. See [the comparison note](CONTEXT.md) for the distinction and credits.

OpenAI Codex developed these proofs, wrote the notes and implemented the checks in a user-directed research session. The two verifier implementations were written in the same project. They use different calculations and share the same input for each mass bound. They have not been independently peer reviewed. No priority claim is made. The source of each note is alongside the PDF and can be compiled from the `papers` directory using XeLaTeX or Tectonic.
