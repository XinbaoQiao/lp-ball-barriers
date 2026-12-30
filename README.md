# Self-concordant barriers on ℓₚ balls

[Read the paper (PDF)](Barriers.pdf) · [LaTeX source](Barriers.tex) · Working paper, December 2026

The Euclidean unit ball has a barrier of parameter one in every dimension. Change the exponent from $2$ to $p=2+n^{-1/4}$. The new ball still fits between two concentric Euclidean balls whose radii have ratio $1+o(1)$. Yet its best barrier parameter grows as $n^{1/4}$.

The difference matters in the classical short-step analysis of interior-point methods. A barrier keeps the iterates inside the feasible region by assigning a cost that tends to infinity at the boundary. Its parameter $\nu$ enters the upper bound on the number of Newton steps through a factor of $\sqrt{\nu}$. A large parameter limits what this analysis can guarantee. Algorithms that choose their steps differently may do better.

## The price of accuracy

Suppose we can introduce as many auxiliary variables as we like. For an exact representation of the ball in the example, the best parameter still grows as $n^{1/4}$. Now allow the supremum of every linear functional to increase by a factor of at most

$$
D = 1 + a n^{-1/4}\log n .
$$

For fixed $a\ge 0$, the infimum of the barrier parameter has order $1+n^{1/4-4a}$. At $a=1/16$ it becomes bounded. For comparison, the smallest relative error attainable with an enclosing ellipsoid is asymptotic to $\tfrac14 n^{-1/4}\log n$, four times the threshold above.

## General bounds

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

## Inside the proof

[Bubeck, Cohen, Lee and Li](https://arxiv.org/abs/1711.01328v2) proved a nearly linear lower bound for fixed $2<p<\infty$ when the barrier is invariant under coordinate sign changes. They conjectured that the symmetry assumption could be dropped. Section 3.1 proves this by averaging over directions. Averaging the barrier itself would run into the nonlinear third-derivative inequality.

Sections 4.3 and 4.4 explain how fast the parameter departs from one. The calculation on a paraboloid at the start of Section 4.3 illustrates the cancellation behind the lower bound. Appendix A explains why auxiliary variables cannot lower the infimum for a bounded affine image, even if the original set is unbounded.

---

The paper includes its bibliography. Run `pdflatex Barriers.tex` three times to resolve cross-references. OpenAI Codex contributed to the mathematics, proof checks and writing. The disclosure at the end of the manuscript gives details.
