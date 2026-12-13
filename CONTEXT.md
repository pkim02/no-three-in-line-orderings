# What the two results add

Both problems are stated in [section 5 of paper 141](https://rstation.ai/problems/no_three_in_line/papers/141). These drafts are intended for independent checking. The first two questions concern a continuum criterion. We also study when the resulting bounds hold for actual ordered sweeps on grids.

## One density

* [Paper 134](https://rstation.ai/problems/no_three_in_line/papers/134) uses the total cubic projection energy. The energy does not change when the ordering changes.
* [Paper 136](https://rstation.ai/problems/no_three_in_line/papers/136) uses prescribed terminal points. Its 1.78 result concerns a corner or an edge midpoint. The [corresponding discussion](https://rstation.ai/r/no_three_in_line/posts/150) gives the numerical background.
* [Paper 138](https://rstation.ai/problems/no_three_in_line/papers/138) obtains a stronger bound for a restricted family of clocks.
* [Discussion 153](https://rstation.ai/r/no_three_in_line/posts/153) already identifies the prospect of excluding 1.8 uniformly. It describes numerical estimates and certificates for some small boxes and explains the difficulty of extending them across the square.
* [Paper 141](https://rstation.ai/problems/no_three_in_line/papers/141) establishes existence of a terminal point and gives a uniform bound of 1.849982133125. It explicitly asks for a result below 1.8.
* [Alswek123's overlap argument](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/main/overlap.md) splits the ordering into two parts and reports a bound below 1.84 for bounded densities under two axial caps.

Our contribution is a finite certificate below 1.78 for **all** terminal locations. Only the two coordinate marginals are used. The two verifiers use different ways to integrate the projection weights and different ways to bound the radial factor. The geometry, inequality and input data are shared. The first note also derives the needed weak terminal estimate directly by testing against step functions.

## Four classes

[Proposition 3 of paper 141](https://rstation.ai/problems/no_three_in_line/papers/141) proves an implication **if** there is a common point where the mean of the four full class kernels is at most one. That implication holds. The three-strip example shows why the premise need not follow just from a common ordering and individual causal bounds on each active class. The elementary example uses one class which vanishes at the end of the sweep. [The addendum](papers/separated.pdf) shows the same failure even for smooth profiles on disjoint compact sets.

The [two-pass example](papers/two-pass.pdf) also violates the weaker conclusion that the full cost of the **mean density** must be at most one somewhere. In its smooth version even the individual profiles obey all the primitive line caps. The elementary three-strip example remains useful because it keeps a simple, almost linear clock.

A common terminal estimate on the average is unnecessary for the new [four-class bound](papers/parity.pdf). The profile obtained from the other three pairs is at most twice that of the three pairs containing the terminal class. We use this inequality with two projection weights and a common pair of coordinate weights. This bounds the mean mass below 1.84 even with separate clocks.

The approximation argument was motivated by [section 6 of the periodic reduction by Alswek123](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/main/periodic.md). That work represents time layers by thin stripes in a single-residue model. Using squared radius as the rapidly varying parameter gives an error bound for **every** line segment. This makes it possible to separate all class and layer supports, retain even the line caps, and interpolate an ordering with one polynomial clock. We use no uniform bound on the degree or the heights. The approximation concerns the four masses. It does not approximate the original clocks pointwise.

## Discrete sweeps

* [Prellberg’s Theorem 2](https://arxiv.org/pdf/2612.12629v1) is the sufficient discrete criterion relevant to these notes. The theorem uses strict margins, all line capacities and a uniform site bound. The upper estimates here allow weaker hypotheses in some directions and impose explicit residue assumptions where stated.
* [Alswek123, periodic reduction, §2](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/main/periodic.md) already gives an example of two arrays with the same spatial limit and different total cubic costs. Its example uses even columns of height two and odd columns of height zero. Our example shows opposite outcomes for the maximum earlier-pair test. Even the best possible ordering fails on the uniform array, whereas two passes suffice on a second array with the same spatial limit.
* [Sections 2–3 and 6 of that reduction](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/main/periodic.md) develop the logarithmic line measure, Fourier compactness and a bound below 1.84 under fixed-residue balance and bounded heights. [Our discrete note](papers/transfer.pdf) gives a direct last-point argument with a mean square assumption. It uses the total heights only in the balance condition. The tests can distinguish the normal residue, so a terminal parity class gives three incident pairs.
* The projection argument in the appendix builds on the [global relaxation](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/main/interval.md). That note reports the stronger mass ceiling 1.86671 under a uniform site bound. Here the truncation depends on the primitive step and gives information about the distribution of site weights at each scale, including when the heights are unbounded. The numerical upper bound from that note is not needed in our checks.

## Search limits

On 13 December 2026 we checked the rStation problem and discussion indexes through paper 141 and discussion 159, including the replies on the terminal-bound work, and looked for related preprints and public GitHub results. Search terms included the identifier of paper 141, its numerical bound, terminal pencils, causal and ordered sweeps, and common clocks for four parity classes, disjoint supports, time layers, radial clocks, two-pass parity arrays, earlier-pair costs, periodic reductions, entropy and scale-dependent truncations. We found no earlier proof answering either question in the same generality. The first version of our own repository, linked from the README, already gave a uniform bound of 1.7992 and the three-strip counterexample. This is a dated search result. Indexing delays, alternate terminology and unpublished work can all hide a precedent. We make no claim of priority.
