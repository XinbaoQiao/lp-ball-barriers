# When two constraints look almost the same

[Read the illustrated guide and full paper (PDF)](Barriers.pdf) · [LaTeX source](Barriers.tex)

Suppose two sensors can each be off by one unit, but they share an error budget. The usual rule is to square the two errors and keep the sum at or below one.

Change the exponent from 2 to 2.1. The radius of the allowed region changes by less than **1.7%** in every direction. On a plot the curves almost overlap.

How much room is left for the second error if the first is already 0.9999?

| Budget rule for the error magnitudes | Limit on the second error |
| --- | ---: |
| Square both | 0.01414 |
| Raise both to the power 2.1 | 0.01773 |

The second sensor now has **about 25% more room**. The first percentage compares the size of the whole region. The second compares the thin slice left after fixing one reading. The [first page of the PDF](Barriers.pdf) shows both views.

## Why an optimizer cares

An interior-point method searches for a solution from inside the allowed region. It uses a penalty that rises steeply near the edge. This penalty is called a *barrier*. The way it bends helps the method decide how far it can safely move.

The usual upper bound on the number of steps depends on a number called the *barrier parameter*. With a sum of squares, the best parameter is one, however many sensors there are. With exponent 2.1, it eventually grows in proportion to the number of sensors.

Could a clever choice of barrier avoid that growth? The paper shows why every standard self-concordant barrier faces the same limitation. Even adding extra variables cannot lower the best parameter if the original set of possible errors must stay exactly the same.

## A choice for the modeler

Imagine combining readings into a weighted sum. We want one model that gives a safe estimate of the worst possible error whenever the weights change.

If the worst case is 10 units, would a bound of 10.6 be acceptable? With a tolerance of 6%, we can use a slightly larger set, provided we keep that promise for **every** choice of weights.

Take 10,000 sensors and an exponent of 2.1. Group the sensors in sets of ten. In each group, take the square root of the sum of squared errors. Apply the original budget rule to those 1,000 group totals and rescale to cover all the possibilities we started with.

| Model | Worst overestimate, rounded |
| --- | ---: |
| Original budget | 0% |
| Groups of ten | 5.64% |
| Best single enclosing ellipsoid | 24.52% |

Grouping meets the 6% tolerance. Even the best single ellipsoid misses it. Section 7 shows the calculation.

If we keep the exponent at 2.1 as we add sensors, any fixed tolerance still leaves the parameter growing linearly. If the exponent moves toward 2, even a shrinking tolerance can make a big difference.

## How much accuracy is enough?

Let $n$ be the number of sensors and set $p=2+n^{-1/4}$. The budget gets closer to a Euclidean ball as $n$ grows. Write $e=n^{-1/4}\log(n)/16$ for a relative tolerance that tends to zero.

| Allowed overestimate of the worst case | How the best barrier parameter grows |
| --- | --- |
| None | In proportion to $n^{1/4}$ |
| Half the tolerance, $e/2$ | In proportion to $n^{1/8}$ |
| The full tolerance, $e$ | Stays bounded as $n$ grows |

The best enclosing ellipsoid needs roughly four times that last tolerance. These are large-dimension estimates. The parameter enters an upper bound on the step count. The table cannot predict a solver's running time.

<details>
<summary>The general bounds for any dimension and exponent</summary>

Write $B_p^n$ for the open unit ball, $\nu_{\ast}$ for the infimum over all standard self-concordant barriers, and $d=|1-2/p|$. With $x=(n-1)^{1/3}d$, the excess over one satisfies

$$
\nu_{\ast}(B_p^n)-1=\Theta(x^2+x^3).
$$

This estimate is uniform for $1\le p\le\infty$. It requires no symmetry of the barrier. For every fixed $p\ne2$, the optimal parameter grows linearly with dimension.

For approximation, use one relatively open convex feasible set $Q$ and one affine map $\pi$ for all objectives. When $d>0$ and $D\ge1$, the bound on the total parameter is

$$
\inf_{B_p^n\subseteq \pi(Q)\subseteq D B_p^n}\nu_{\ast}(Q)
=\Theta(1+nd^3 D^{-2/d}).
$$

At $p=4$ this gives $\Theta(1+n/D^4)$. Even allowing a factor of two in every objective leaves the parameter linear in dimension.

</details>

## Where to find the proofs

The working paper is titled *Sharp Bounds for Self-Concordant Barriers on ℓₚ Balls and Their Approximate Lifts*.

- **Section 3.1** compares weights spread over all sensors with larger weights on a random subset. It addresses a [conjecture of Bubeck, Cohen, Lee and Li](https://arxiv.org/abs/1711.01328v2) about barriers with no symmetry assumptions.
- **Sections 4.3 and 4.4** explain how the parameter first rises above one as the exponent moves away from two.
- **Sections 5–7** show how to group coordinates and derive the tradeoff in the table. **Appendix A** explains why adding variables cannot lower the best parameter for an exact representation of a bounded set.

December 2026. OpenAI Codex contributed to the mathematics, proof checks and writing. The PDF describes its role. To build the paper with a LaTeX installation that includes TikZ, run `pdflatex Barriers.tex` three times.
