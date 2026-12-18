# Two independent calculations

## Registered verifier

Obtain [the task](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/dae5be249ad02623ba54ac2201d97532e498ae38/tasks/PC-000429) separately under its access conditions. Use Linux with Python and `mpmath`. Starting in a fresh task directory, put the single submitted file in `submission/stack.json` and run:

```sh
python3 -I tests/verifier/check.py submission
```

The local runs used Python 3.14.4 and mpmath 1.4.1 on Ubuntu under WSL. The two files used by the checker were copied unchanged to a fresh directory for each run. The Git blob IDs were verified against the pinned revision before execution.

| File | Git blob | SHA-256 |
|---|---|---|
| `tests/verifier/check.py` | `e8179d5459de471e4fc3770d9710477ee1ac814d` | `42dd7cb53b39c3d9f9ada1c56fa6266b395ca9b01e202e92b4b6640bc7b29e38` |
| `tests/verifier/records.json` | `4225058a79893ddff26139b71a6d076b9b8aa91c` | `7b80c2902eddce2ae2d6cb206ca4e560bcf1b7f22fc88dbc0bbde965e8f61a6d` |

The [raw JSON](check_output.txt) is the local verdict for this submission. The record flag uses the bundled reference score of 58. The comparison with the subsequently accepted score of 53 uses the [public result](sources.md).

## Independent interval checks

The [independent program](verify.py) uses integer intervals with endpoints in units of $10^{-70}$. The [elementary routines](enclose.py) round products and quotients outwards, use integer square roots, and enclose $\pi$ by Machin's identity and alternating remainders. After reducing each phase to absolute value at most one, the sine and cosine Taylor remainders are at most $1/59!$, covered by one interval unit.

At 1550 nm the low- and high-index quarter waves have widths 775,000 and 352,625 ticks respectively (2,912 ticks per nm). The [reference prescription](sources.md) repeats $(2L,H,3L,H,L,H,3L,H)$ four times, giving $d_*=33{,}542{,}000$ ticks. For a candidate of thickness $d$, append a section of vacuum of length $d_*-d$ for the calculation only. Use a consistent length unit throughout and a period $W=3{,}100{,}000$ nm.

For the squared transverse ratio $u=(m\lambda/W)^2$, write $q_n=\sqrt{n^2-u}$ and $Y_n=n^2/q_n$. At an interface from medium $a$ to $b$, set $r=(Y_a-Y_b)/(Y_a+Y_b)$ and $t=1+r$. Let $h=\exp(2\pi i q_b d_b/\lambda)$ propagate through the next film. Starting with reflection zero and transmission one, the backward recursion replaces the load $(R,T)$ with

$$
\left(\frac{r+h^2R}{1+rh^2R},\frac{thT}{1+rh^2R}\right).
$$

The ports are both vacuum. Flux balance is checked at the end. Opposite orders coincide because only $m^2$ enters. Each row of [bounds.csv](bounds.csv) gives the complex transmission error rounded up and transmitted power rounded down to 12 decimal places. Diagonality in the Fourier basis makes the largest such error an operator norm bound.

## Uniform check between angular samples

The [polynomial calculation](polynomial.py) uses the same elementary intervals, with a separate forward matrix product. Write $\lambda=A+(B-A)x$ in a selected wavelength window and $u=y(34\lambda/W)^2$, with $x,y$ independently in $[0,1]$. For each layer, including the vacuum segment, multiply on the left by the real matrix with rows $(\cos\phi,\sin\phi/Y_n)$ and $(-Y_n\sin\phi,\cos\phi)$, where $\phi=2\pi q_n d_n/\lambda$.

For product $M$ and exterior admittance $Y=Y_1$, put $Z=Y(M_{11}+M_{22})+i(Y^2 M_{12}-M_{21})$, $G=4Y^2$. Then $t=\sqrt G/\bar Z$. The unit determinant identity gives $|Z|^2-G=Y^2(M_{11}-M_{22})^2+(Y^2M_{12}+M_{21})^2\ge0$. With $Z_0$ for the reference, strict positivity of

$$
e^2|Z|^2|Z_0|^2-G|Z-Z_0|^2,\qquad G-p|Z|^2
$$

establishes error below $e$ and power above $p$ throughout the window.

Each quantity is represented by a polynomial and a uniform absolute remainder. Products include both input uncertainties, all coefficient rounding errors, and the sum of the absolute values of terms discarded above total degree ten. Inverse wavelength and inverse square root use geometric and binomial series. Sine and cosine expand around the phase at $x=y=0$. All series coefficients have magnitude at most one. For argument bounded by $q<1$, the tail after degree ten is bounded by $q^{11}/(1-q)$. Finally expand each variable in the Bernstein basis, using $x^i=\sum_{j=i}^d\binom ji B_{j,d}(x)/\binom di$. Every contribution is rounded down. Since the basis is nonnegative and sums to one, the minimum tensor coefficient minus the accumulated remainder is a lower bound. This check supplements the discrete score.
