# An improved unconditional upper bound for Brun's constant

**Theorem.** $B = \sum_{p,\,p+2 \text{ prime}} \left(\frac1p + \frac1{p+2}\right) < 2.28105$.

This improves the unconditional bound $B < 2.288490$ of Platt and Trudgian
(*Improved bounds on Brun's constant*, in: From Analysis to Visualization, Springer
Proc. Math. Stat. 313 (2020); arXiv:1803.01925 gives $2.288513$). The whole
improvement comes from one change to their argument. Every constant is taken from
their paper.

## The idea

Platt and Trudgian (PT, Lemma 3) start from

$$B \le B(x_0) + 2\int_{x_0}^\infty \frac{d\pi_2(t)}{t}
   = B(x_0) - \frac{2\pi_2(x_0)}{x_0} + 2\int_{x_0}^\infty \frac{\pi_2(t)}{t^2}\,dt ,$$

and then bound $\pi_2(t)$ for every $t \ge x_0$ by the Riesel–Vaughan sieve bound
$U(t) + 2t^{1/2}$ (PT Lemma 2), where

$$U(x) = \frac{8Cx}{\log x\,(\log x + F(x))}.$$

At $x_0 = 4\cdot 10^{18}$, $U(x_0)$ is about $6.4$ times the true value
$\pi_2(x_0) = 3\,023\,463\,123\,235\,320$. That loss carries over to every
$t > x_0$, even though the twin primes up to $x_0$ have been counted exactly.

The fix is to integrate by parts against $\pi_2(t) - \pi_2(x_0)$ instead of
$\pi_2(t)$. This counts only the twin primes in $(x_0, t]$, and the sieve is
applied only to that interval:

$$B \le B(x_0) + 2\int_{x_0}^\infty \frac{\pi_2(t)-\pi_2(x_0)}{t^2}\,dt
   \le B(x_0) + 2\int_{0}^\infty \frac{U(y+1) + 2(y+1)^{1/2}}{(x_0+y)^2}\,dy .$$

**Why the sieve bound holds on a shifted interval.** PT Lemma 2 (Riesel–Vaughan
(3.20)) comes from the Montgomery–Vaughan large sieve (PT Theorem 2, with
Preissmann's $\rho$). That sieve applies to *any* set of integers in an interval
$[M+1, M+N]$, and its bound $Z \le L^{-1}$ depends only on $N$, $z$ and the
$\omega(p)$, not on $M$.

- Take the set of $n \in (x_0, x_0 + y]$ such that $n$ and $n+2$ are both prime and
  greater than $z$. Then $\omega(2) = 1$ and $\omega(p) = 2$ for $p > 2$, the same
  data as in Riesel–Vaughan's argument with $N = \lceil y \rceil$. So Riesel–Vaughan's
  bound on $L^{-1}$ applies verbatim.
- Twin primes in the interval that are $\le z + 2$ are covered by the same
  $2\pi(z) + 1 \le 2N^{1/2}$ term. They exist only when $z > x_0$.

This gives $\pi_2(x_0+y) - \pi_2(x_0) \le U(\lceil y \rceil) + 2\lceil y\rceil^{1/2}$.

## Constants (all from PT)

| Constant | Value |
| --- | --- |
| $C$ | $< 1.320324$ |
| $A_6$ | $> 8.72606$ |
| $A_7$ | $> -8.13199$ |
| $A_8$ | $< 14580.01753$ (with $\alpha = 2/5$) |
| $A_9$ | $< 27.63359$ |
| $x_0$ | $4\cdot 10^{18}$ |
| $B(x_0)$ | $< 1.840518$ (PT Lemma 6) |

$F(x) = \max\{0,\ A_6 + A_7/\log x - A_8/(x^{\alpha/2}\log x) - A_9/(x^{1/2}\log x)\}$.

## Certified evaluation

`certify.py` uses `mpmath` interval arithmetic at 40 digits and takes upper
endpoints throughout. It bounds the integral as follows.

- **Main range.** For $\log y \in [16, 20000]$, split into cells of width
  $0.001\max(1, \log y/40)$ in $\log y$. On each cell, bound the decreasing factor
  $8C/(L(L+F))$ by its value at the left end ($F$ is increasing in $L$). Then
  integrate $y/(x_0+y)^2$ exactly, with antiderivative $\log(x_0+y) + x_0/(x_0+y)$.
- **$y \le e^{16}$.** Use the trivial count $\le y + 1$.
- **$y \ge e^{20000}$.** Use $F \ge 0$, which gives $16C/20000$, as in PT.
- **$\sqrt{y}$ term.** Use $\int_0^\infty \sqrt y/(x_0+y)^2\,dy = \pi/(2\sqrt{x_0})$.
- **Rounding from $y$ to $\lceil y \rceil$.** Add an explicit margin term.

Output: `B < 2.2810409776...`

As a sanity check, the same code with PT's unshifted integrand reproduces their
$2.288490$ (published constants) and $2.288513$ (arXiv constants).

## Remarks

- The gain is $\approx 0.0075$, which is about $1.7\%$ of the sieve tail. PT §4.3
  observed that idealising *all* the lower-order constants (taking Selberg's
  $\rho = 1$ and $A_7 = A_8 = A_9 = 0$) would only reach $2.28545$. The shift beats
  that ideal while keeping all of PT's proven constants.
- The shift also combines with every improvement listed in PT §4.3, but those
  change the bound only by $< 10^{-4}$.

Prepared with AI assistance (Claude, Anthropic).
