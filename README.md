# Self-concordant barriers on ℓₚ balls

In the first quadrant the unit circle has equation $x^2+y^2=1$. Replacing 2 by 2.1 changes the radius by less than 1.7% in every direction. Near the right edge, at $x=0.9999$, the height above the horizontal axis increases by about 25%. The first page of the [paper](Barriers.pdf) shows both measurements.

An interior-point method uses a penalty called a barrier to keep its iterates inside the feasible region. The barrier parameter enters the usual upper bound on the number of steps. For a Euclidean ball the best possible parameter is one in every dimension. For every fixed exponent other than two, the optimal parameter grows in proportion to the dimension. The proof applies to arbitrary barriers and resolves the [conjecture of Bubeck, Cohen, Lee and Li](https://arxiv.org/abs/1711.01328v2).

## Dependence on dimension and accuracy

For $p=2+n^{-1/4}$, the ball approaches a Euclidean ball as the dimension $n$ increases. The optimal barrier parameter still grows as $n^{1/4}$. If every linear objective may be overestimated by a relative amount of $n^{-1/4}\log(n)/16$, the parameter stays bounded. This tolerance tends to zero.

Section 3.1 compares two ways of drawing a random direction. Both give the same average for every quadratic polynomial. A linear objective optimized over the ball separates them. In the 16-dimensional example in Figure 2, the average optimal values are 8 and 5.545. Near parameter one, the proof in Section 4.3 uses the cancellation of the two signed areas in Figure 3.

<details>
<summary>General bounds and notation</summary>

Write $B_p^n$ for the open unit ball, $\nu_{\ast}$ for the infimum over all standard self-concordant barriers, and $d=|1-2/p|$. With $x=(n-1)^{1/3}d$, the excess over one satisfies

$$
\nu_{\ast}(B_p^n)-1=\Theta(x^2+x^3).
$$

This estimate is uniform for $1\le p\le\infty$. It requires no symmetry of the barrier. For every fixed $p\ne2$, the optimal parameter grows linearly with dimension.

The approximation uses one relatively open convex feasible set $Q$ and one affine map $\pi$ for all objectives. When $d>0$ and $D\ge1$, the bound on the total parameter is

$$
\inf_{B_p^n\subseteq \pi(Q)\subseteq D B_p^n}\nu_{\ast}(Q)
=\Theta(1+nd^3 D^{-2/d}).
$$

At $p=4$ this gives $\Theta(1+n/D^4)$. Even allowing a factor of two in every objective leaves the parameter linear in dimension.

</details>

## Flow in water distribution networks

A network designer evaluating pipe diameters needs the flow in each pipe and the pressure at each junction. The flow must meet local demand. Two pipes with the same endpoints must also give the same loss of hydraulic head.

Under the [Hazen-Williams law](https://epanet-manual.readthedocs.io/en/latest/3_network_model.html), head loss is proportional to flow magnitude raised to the power 1.852. Integrating gives a cost with exponent 2.852. Minimizing the sum of these costs subject to flow conservation solves the [fixed-demand flow problem](https://arxiv.org/abs/2010.03422) for the three networks below.

Section 6 groups coordinates and measures the Euclidean length of each group. We used the corresponding approximation to compute starting flows, then solved the original hydraulic equations. In the Hanoi model, pairing pipes in file order gave a starting flow within 0.011% of the minimum cost. The largest discrepancy in the head loss on a pipe was still 0.284 metres. None of the nine grouped starting points passed all the accuracy checks before correction.

### Median time per solve in milliseconds

| Complete call, milliseconds | Fossolo | Hanoi | New York tunnels |
| --- | ---: | ---: | ---: |
| Cycle Newton | 0.707 | 0.363 | 0.230 |
| Resistance-weighted start | 0.618 | 0.312 | 0.244 |
| Nodal Newton | 0.634 | 0.359 | 0.215 |
| One group, then correction | 0.566 | 0.312 | 0.223 |
| File-order pairs, then correction | 0.863 | 0.431 | 0.382 |
| Shuffled pairs, then correction | 0.957 | 0.501 | 0.400 |

The first three methods solve the original problem directly. Both pairing rules took longer than the fastest direct method on all three networks. On Fossolo, pairing in file order reduced the number of Newton steps on the original equations from nine to six. Computing the starting point took six additional steps on systems of the same size.

A single group gave a weighted least-squares starting point. Only Fossolo showed a consistent saving across processes. This initialization can be used independently of the barrier theorem.

These three small, static [network models](https://github.com/KIOS-Research/EPANET-Benchmarks/tree/aaa7346607f080ecea7fae834944739b3385ba32) use published diameters and demands. Fossolo models a district of Bologna. The comparison covers local implementations of the flow equations. It excludes field measurements, pipe sizing, service pressure certification and timings of the EPANET executable.

The theorems concern the entire ball. Flow conservation restricts the problem to a slice, so the bounds do not predict the number of steps on these networks. The proof for the implicit barrier near two gives no guarantee that it applies at $p=2.852$. We did not evaluate that barrier in the timing study.

## Reproducing the calculations

The [Python script](hydraulics.py) requires Python 3.11 or later and NumPy.

```sh
python hydraulics.py --output run1.json
```

The script reads three small files from a pinned GitHub revision, checks their SHA-256 hashes, prints a CSV summary and saves the solutions and timing samples. For offline use, pass `--inputs DIR` with the same bytes named `FOS.inp`, `HAN.inp` and `NYT.inp`. Run in three fresh processes with different output names to reproduce the protocol. Times will vary.

Each process uses two warmups and 31 paired batches of ten fresh calls per method and network. Each call includes parsing the input from memory, setup, solution, correction and head recovery. Timing excludes file transfer, imports, disk access and independent verification. The table reports the median of the three process medians.

The tolerances were $10^{-9}$ cubic metres per second for maximum flow imbalance, $10^{-6}$ metres for maximum pipe head residual and $10^{-8}$ for the relative primal-dual discrepancy. All 18 combinations of method and network passed in each of three processes. We checked 54 saved solutions and compared the last output of each batch with the corresponding saved solution.

The [timing data](timings.csv) contain one row per process, network and method. Each ratio divides the batch time of the fastest direct method by the batch time of the method in that row. Values above one indicate a shorter runtime. The reference method is selected by its median time for each process and network. Quantiles describe variation across batches.

## Paper

[Sharp Bounds for Self-Concordant Barriers on ℓₚ Balls and Their Approximate Lifts](Barriers.pdf). Working paper, December 2026. The [LaTeX source](Barriers.tex) uses TikZ. Compile it with three runs of `pdflatex Barriers.tex`.

OpenAI Codex contributed to the mathematical work, numerical study and writing. The acknowledgments in the paper describe its role.
