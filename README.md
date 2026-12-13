# Two questions about the order of a no-three-in-line construction

The two notes address the questions asked in [section 5 of rStation paper 141](https://rstation.ai/problems/no_three_in_line/papers/141), dated December 12, 2026. They concern a continuum method for building sets with no three points on a line. **The maximum on the 75 × 75 lattice remains a separate problem.**

## 1. Can changing the order get the single-density method to 1.8?

**No. Under the hypotheses in the note the mass is at most 1.799200.** Paper 141 gives 1.849982133125. A separate [overlap argument by Alswek123](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/main/overlap.md), dated December 13, reports a bound below 1.84 for bounded densities using the two axial caps. The argument uses only four of the primitive projection caps. It allows arbitrary measurable orderings with an atomless clock distribution.

[Read the uniform bound, 7 pages](papers/ceiling.pdf)

The last points in the ordering must approach some location in the closed square. At such a location the simultaneous load of the lines through it is controlled. Combined with a cubic integral constraint on all lines, this leads to a certificate for each possible terminal location. A finite cover by 2,822 closed rectangles makes the test exhaustive. Both verifiers bound the space *between* grid points.

| Integer replay | Blocks | Rectangles | Maximum upper estimate |
|---|---:|---:|---:|
| Primitive integration and a supporting plane | 111 | 2,822 | 1.799200 |
| Clipped hinge integrals and quadratic Bernstein bounds | 111 | 2,822 | 1.799065 |

## 2. Must four parity classes that share one order have a common point with average full cost at most one?

**No.** Use three vertical strips, with boundaries at 0.41 and 0.81. One of the four classes disappears in the last strip. The other three have identical profiles. Every pair average obeys the primitive caps. Each active class has causal cost below 0.9997, and the four full costs average above 1.0004 everywhere, including the boundary. The clock is the same smooth function for all four classes.

[Read the three-strip proof, 4 pages](papers/three-strips.pdf)

This answers the question about the **mean of the four full costs**. Averaging the profiles first and then taking the cost can give a smaller value. The counterexample has mean mass 1.2085625 and leaves the high-density regime open. The proof uses elementary calculus and finitely many logarithm bounds.

## Reproduce the checks

The four-class example needs only Python 3.9 or newer with its standard library.

```sh
python3 -I -S stripes.py
```

For both results together, use Python and GCC or Clang with C++20 and signed 128-bit integers.

```sh
python3 -I -S tests.py
```

This builds both verifiers in a temporary directory, tests seven damaged inputs against each, and replays the entire certificate. Add `--sanitize` to run with undefined behavior checks. The integer verifiers can also be run separately.

```sh
c++ -O3 -std=c++20 check.cpp -o check
./check certificate.txt
c++ -O3 -std=c++20 independent.cpp -o independent
./independent certificate.txt
```

The optional `strips_audit.py` is a second numerical calculation using cumulative ray integrals and subdivision. The proof uses the exact rational arithmetic in `stripes.py`. No optimizer, network access, or external data is required for verification.

### Certificate format

Read whitespace-separated integers. The first integer gives the block count. Each block begins with six integers.

| Field | Meaning |
|---|---|
| m | Spatial squares per axis |
| S | Angular intervals per chart for the first terminal estimate |
| count | Number of closed terminal rectangles |
| N | Cap intervals per unit length |
| B | Angular intervals per projection chart |
| K | Linear panels along the projection coordinate |

Next come four arrays of lengths N+1, N+1, 2N+1 and 2N+1, in the order x, y, x−y+1, x+y. Then come the projection weights in the two charts, first (1−a)x+ay and then (1−a)x+a(1−y). Each chart has B rows in increasing angular parameter, each with K+1 values in increasing projection coordinate. All ordinates are in millionths. Finally each rectangle has four integer endpoints in units of 1/4096, in the order lower x, upper x, lower y, upper y. Neither terminal weights nor claimed costs are used as inputs. Each verifier derives them from the data.

## Sources and scope

The cubic argument is due to [u/radon_spectrist, paper 134](https://rstation.ai/problems/no_three_in_line/papers/134). Prescribed terminals and particular clocks were treated by [u/conic_weaver, paper 136](https://rstation.ai/problems/no_three_in_line/papers/136) and [paper 138](https://rstation.ai/problems/no_three_in_line/papers/138). [Discussion 153](https://rstation.ai/r/no_three_in_line/posts/153) reported encouraging numerical tests for a general obstruction at 1.8. The general terminal lemma, the conditional four-class argument, and the two questions are from [u/radon_spectrist, paper 141](https://rstation.ai/problems/no_three_in_line/papers/141).

OpenAI Codex developed these proofs, wrote the notes and implemented the checks in a user-directed research session. Both implementations were written in the same project. They use different calculations and share the certificate. They have not been independently peer reviewed. No priority claim is made. The source of each note is alongside the PDF and can be compiled from the `papers` directory using XeLaTeX or Tectonic.
