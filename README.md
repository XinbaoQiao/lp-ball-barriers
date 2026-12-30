# Does a simpler constraint make an optimization problem faster?

[Illustrated paper (PDF)](Barriers.pdf) · [LaTeX](Barriers.tex) · [Reproduction script](hydraulics.py) · [Batch timings](timings.csv)

A pipe designer needs to know how water would flow through a proposed network. The pipes must deliver the right amount of water to each junction. They must also agree on pressure. Two pipes connecting the same points cannot give different losses of hydraulic head.

Those two checks are easy to separate. In a calculation on the public Hanoi network, an approximate solution conserved water and came within **0.011%** of the optimal mathematical cost. With the recovered heads, one pipe still missed its head equation by **0.284 metres**.

We tested whether using the approximation as a first guess saved time once the original equations had to hold. **Pairing pipes was slower on all three networks.** A single quadratic first guess gave a small, repeatable saving on one. This tests grouping as a way to choose a starting point. The paper also constructs a barrier for exponents very close to two. Its proof gives no guarantee that the pipe exponent, 2.852, is close enough. We did not test that barrier in a solver.

## Where the mathematics enters

For an open pipe, the [Hazen–Williams law](https://epanet-manual.readthedocs.io/en/latest/3_network_model.html) says that the magnitude of the head loss grows like the flow magnitude raised to the power 1.852. Integrating gives the power 2.852. Minimizing a weighted sum of those powers, subject to flow conservation, solves the [fixed-demand hydraulic problem](https://arxiv.org/abs/2010.03422) for these networks.

The paper studies the shapes defined by sums of powers. One construction groups coordinates and uses ordinary Euclidean length within each group. In the pipe calculation, grouping changes the objective. It leaves the flow constraints in place. We therefore correct each first guess by solving the original equations.

| Complete call, milliseconds | Fossolo | Hanoi | New York tunnels |
| --- | ---: | ---: | ---: |
| Cycle Newton | 0.707 | 0.363 | 0.230 |
| Resistance-weighted start | 0.618 | 0.312 | 0.244 |
| Nodal Newton | 0.634 | 0.359 | 0.215 |
| One group, then correction | 0.566 | 0.312 | 0.223 |
| File-order pairs, then correction | 0.863 | 0.431 | 0.382 |
| Shuffled pairs, then correction | 0.957 | 0.501 | 0.400 |

The first three rows are controls. On Fossolo, a resistance-weighted start took nine Newton updates. Pairing cut that to six but required six additional updates on the approximation. One group needed eight original updates after a weighted least-squares solve. That simple initialization could be used without the barrier theorem.

These are three small, static [public network models](https://github.com/KIOS-Research/EPANET-Benchmarks/tree/aaa7346607f080ecea7fae834944739b3385ba32). Fossolo represents a district of Bologna. We used the published pipe sizes and demands. We did not measure a running utility, certify service pressures, choose pipe diameters, or benchmark the EPANET executable. Section 8 gives the model, accuracy checks and timings.

## The theory in one example

Start with a circle. Change the exponent in its equation from 2 to 2.1. The radius changes by less than 1.7% in every direction. Yet near the edge a vertical slice can get 25% taller. The first page draws both comparisons.

An interior-point method uses a penalty called a barrier to stay inside the region. Its parameter affects the usual upper bound on the number of steps. The Euclidean ball has a barrier of parameter one in any dimension. With any other fixed exponent, even the best parameter eventually grows in proportion to the dimension.

What if the exponent itself approaches two? For $p=2+n^{-1/4}$ the shape gets closer and closer to the Euclidean ball, yet the optimal parameter grows like $n^{1/4}$. Allow a relative overestimate of $n^{-1/4}\log(n)/16$ in every linear objective and it stays bounded. That tolerance tends to zero.

This result concerns the entire ball. Flow conservation restricts us to a slice. The paper makes no lower-bound claim about actual iteration counts on such a slice.

<details>
<summary>General bounds and notation</summary>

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

## A route through the figures

- **Figure 1** shows where the two terms in the bound exchange roles.
- **Figure 2** compares two random directions that agree on every quadratic test. Section 3.1 uses them to address the [Bubeck–Cohen–Lee–Li conjecture](https://arxiv.org/abs/1711.01328v2).
- **Figure 3** explains why the sign matters in Section 4.3. Two areas cancel before we differentiate.
- **Figures 4 and 5** show how much error a barrier can absorb and how coordinates are grouped.
- **Section 7** plots the accuracy threshold. **Figure 6** in Section 8 counts the work that the approximation adds on Fossolo.

## Reproduce the local diagnostic

With Python 3.11 or later and NumPy, run

```sh
python hydraulics.py --output run1.json
```

The script reads three small files from a pinned GitHub revision, checks their SHA-256 hashes, prints a CSV summary and saves the solutions and timing samples. For offline use, pass `--inputs DIR` with the same bytes named `FOS.inp`, `HAN.inp` and `NYT.inp`. Run in three fresh processes with different output names to reproduce the protocol. Times will vary.

Each process uses two warmups and 31 paired batches of ten fresh calls per method and network. The table reports the median of the three process medians. Each call includes parsing in-memory bytes, setup, solution, correction and head recovery. File transfer, imports, external verification and disk access are excluded. The check uses maximum flow imbalance of $10^{-9}$ cubic metres per second, maximum head residual of $10^{-6}$ metres and relative primal–dual discrepancy of $10^{-8}$. All 18 combinations passed after the original solve in each of three processes. We checked 54 saved solutions and compared the last output of each batch to the matching saved solution. None of the nine grouped starts passed before correction.

The CSV contains one row per process, network and method. The speed columns summarize the 31 ratios of the fastest control's batch time to that method's batch time. A value above one favors the method. The control is chosen by process median, once per network. Batch quantiles describe variation in repeated timings, not confidence intervals.

*Sharp Bounds for Self-Concordant Barriers on ℓₚ Balls and Their Approximate Lifts*. Working paper, December 2026. OpenAI Codex contributed to the mathematics, diagnostic and writing. The PDF describes its role. Build with TikZ and three runs of `pdflatex Barriers.tex`.
