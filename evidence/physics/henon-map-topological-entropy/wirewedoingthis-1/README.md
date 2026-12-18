# Certified upper bound strictly below $\ln 2$ for the topological entropy of the classical Hénon map

We prove the rigorous upper bound

$$h_{\mathrm{top}}(H|_K) \le \frac{1}{2}\ln\!\left(\frac{383}{100}\right) < 0.6714324015962774 < \ln 2 \approx 0.6931471806$$

for the classical Hénon diffeomorphism

$$H(x, y) = \left(1 + y - \frac{7}{5}x^2,\; \frac{3}{10}x\right)$$

on its **full** compact invariant set of bounded orbits $K = \{z \in \mathbb{R}^2 : \{H^n(z)\}_{n \in \mathbb{Z}} \text{ is bounded}\}$. This strictly improves Newhouse's 1988 upper bound $\ln 2$ by a margin greater than $0.021714$ and sits within $2.6\%$ of the exact single-cocycle Lyapunov floor at the inner fixed point $p_+ \in K$, where $\chi_1(\delta_{p_+}) = \ln|\lambda_1(p_+)| \approx 0.6542705$.

Combining this proved upper bound with the published rigorous lower bound $h_{\mathrm{top}}(H|_K) > 0.46469$ (Newhouse, Berz, Grote, and Makino, *Contemp. Math.* 469 (2008) 243–270, explicitly permitted as the lower endpoint for a one-sided certified enclosure) yields the certified interval

$$h_{\mathrm{top}}(H|_K) \in [0.46469,\; 0.6714324015962774].$$

Every arithmetic step of the upper-bound proof in `run.py` uses **exact arbitrary-precision integers, exact `fractions.Fraction`, and directed-rounded `decimal.Decimal` (`+`, `-`, `*`, `/` only)** — no floating-point operation enters the certification.

---

## 1. Global containment of $K$ on all of $\mathbb{R}^2$

Let $\{(x_n, y_n)\}_{n \in \mathbb{Z}}$ be any bounded full orbit of $H$ with $a = 7/5$ and $b = 3/10$, and let $S = \sup_{n \in \mathbb{Z}} |x_n| < \infty$. Since $y_n = b x_{n-1}$ and $x_{n+1} = 1 + y_n - a x_n^2$, every $n \in \mathbb{Z}$ satisfies

$$a x_n^2 = 1 + b x_{n-1} - x_{n+1} \le 1 + (1 + b) S.$$

Taking the supremum over $n \in \mathbb{Z}$ gives

$$a S^2 \le 1 + (1 + b) S \iff 14 S^2 - 13 S - 10 \le 0 \iff (7 S - 10)(2 S + 1) \le 0.$$

Since $S \ge 0$, this forces $S \le \frac{10}{7} < 2$, and therefore

$$|x_n| \le \frac{10}{7} < 2, \qquad |y_n| = \frac{3}{10}|x_{n-1}| \le \frac{3}{7} < \frac{1}{2} \qquad (\forall n \in \mathbb{Z}).$$

Hence the entire bounded invariant set $K \subset \mathbb{R}^2$ lies strictly inside the closed rectangle

$$R_0 = [-2, 2] \times \left[-\frac{1}{2}, \frac{1}{2}\right].$$

---

## 2. Exact integer closed-box cover and ergodic SCC decomposition

For $L = 4, 5, \dots, 10$, we partition $R_0$ into $N_g \times N_g$ closed dyadic boxes ($N_g = 2^L$, $\mathrm{half} = 2^{L-1}$):

$$B(i_x, i_y) = \left[\frac{X_0}{2^{L-2}},\; \frac{X_0 + 1}{2^{L-2}}\right] \times \left[\frac{Y_0}{2^L},\; \frac{Y_0 + 1}{2^L}\right], \qquad X_0 = i_x - \mathrm{half},\; Y_0 = i_y - \mathrm{half}.$$

For any $(x, y) \in B(i_x, i_y)$, writing $X = 2^{L-2} x \in [X_0, X_0+1]$ and $Y = 2^L y \in [Y_0, Y_0+1]$, the exact range $[A, B]$ of $X^2$ on $[X_0, X_0+1]$ ($A = 0$ if $X_0 \le 0 \le X_0 + 1$, else $\min(X_0^2, (X_0+1)^2)$; $B = \max(X_0^2, (X_0+1)^2)$) gives exact integer bounds on the image $H(x, y) = (x', y')$:

$$2^{L-2} x' = \frac{5 \cdot 2^{2L-4} + 5 \cdot 2^{L-4} Y - 7 X^2}{5 \cdot 2^{L-2}} \in \left[\frac{N_{xL}}{D_x},\; \frac{N_{xU}}{D_x}\right], \qquad 2^L y' = \frac{12 X}{10} \in \left[\frac{12 X_0}{10},\; \frac{12(X_0 + 1)}{10}\right].$$

A closed target box $[k, k+1]$ intersects a closed rational interval $[u/d, v/d]$ ($d > 0$) if and only if $k \ge \lceil u/d \rceil - 1$ and $k \le \lfloor v/d \rfloor$. Thus our exact integer box-image rule includes **every** closed box $B'$ satisfying $H(B) \cap B' \ne \emptyset$, including boundary-touching intersections.

At each level $L = 4, \dots, 10$, iteratively discarding boxes lacking either an incoming edge or an outgoing edge among surviving boxes preserves every full orbit in $K$ (because every $z \in K$ has both $H^{-1}(z) \in K$ and $H(z) \in K$). Subdividing each surviving box into its 4 congruent children at level $L+1$ covers the exact same set, so by induction the final surviving set $V_2$ at $L = 10$ ($18{,}333$ boxes) satisfies $K \subset \bigcup_{u \in V_2} B_u$, and its directed transition graph $G_2 = (V_2, E_2)$ contains an edge $u \to v$ whenever $H(B_u) \cap B_v \ne \emptyset$.

**Reduction to non-trivial strongly connected components (SCCs).** By the variational principle (Goodwyn 1969, Goodman 1971),

$$h_{\mathrm{top}}(H|_K) = \sup_{\mu \in \mathcal{E}(H|_K)} h_\mu(H),$$

where $\mathcal{E}(H|_K)$ denotes the ergodic $H$-invariant Borel probability measures on $K$. Fix any $\mu \in \mathcal{E}(H|_K)$, and let $U = \{u \in V_2 : \mu(B_u) > 0\}$. For any $u, v \in U$, ergodicity of $\mu$ implies $\mu\!\left(\bigcup_{k \ge 1} H^{-k}(B_v)\right) = 1$, so there exists $k \ge 1$ and $z \in B_u \cap H^{-k}(B_v) \cap K$. Choosing any boxes $B_{w_j} \in V_2$ containing $H^j(z)$ for $1 \le j \le k-1$ yields a directed path $u \to w_1 \to \dots \to w_{k-1} \to v$ of length $k \ge 1$ in $G_2$ (even if $H^j(z)$ lies on a box boundary, because boxes are closed and all boundary intersections are edges). Applying this to every pair $(u, v) \in U \times U$ shows that $U$ lies inside a **single non-trivial SCC** $C_\mu$ of $G_2$ (size $> 1$ or carrying a self-loop). Since $\mu\!\left(\bigcup_{u \notin U} B_u\right) = 0$ and $K_{C_\mu} := \bigcup_{u \in C_\mu} B_u$ is closed, $\operatorname{supp}(\mu) \subset K_{C_\mu}$; by $H$-invariance of $\operatorname{supp}(\mu)$, every point in $\operatorname{supp}(\mu)$ has its entire full orbit inside $K_{C_\mu}$.

---

## 3. Exact hyperbolic isolation of the outer fixed point $p_-$

The outer fixed point $p_- = \left(\frac{-7 - \sqrt{609}}{28},\; \frac{3}{10} x_-\right) \approx (-1.13135, -0.33941) \in K$ has largest Lyapunov exponent $\ln|\lambda_1(p_-)| \approx 1.18167 > \ln 2$, so any global Ruelle bound $< \ln 2$ must rigorously separate $p_-$ from the rest of $K$.

At $L = 10$, Tarjan's algorithm partitions the non-trivial SCCs of $G_2$ into:
- **2 small negative-$x$ SCCs** (5 boxes total, verified to contain $p_-$) whose every box satisfies $x \le x_{\max} = X_{\max} / 2^{L-2} < 0$ with the exact integer inequality
  $$2 a (-x_{\max}) > 1 + b \iff 140(-X_{\max}) > 65 \cdot 2^{L-2};$$
- **1 main SCC $M_2$** ($17{,}279$ boxes, $124{,}550$ directed 2D edges, verified to contain the inner fixed point $p_+$).

**Lemma (Zero entropy on isolated negative-$x$ SCCs).** *If a 2D SCC $C$ satisfies $x \le x_{\max} < 0$ with $2a(-x_{\max}) > 1 + b$, then $K_C$ contains at most one full orbit of $H$, and therefore $h_\mu(H) = 0$ for every $\mu \in \mathcal{E}(H|_K)$ supported in $K_C$.*

*Proof.* Let $\{(x_{1,n}, y_{1,n})\}$ and $\{(x_{2,n}, y_{2,n})\}$ be any two full orbits staying inside $K_C$, and set $\delta_n = x_{1,n} - x_{2,n}$ and $M = \sup_{n \in \mathbb{Z}} |\delta_n| < \infty$. Subtracting the Hénon recurrences gives

$$\delta_{n+1} - b \delta_{n-1} = -a(x_{1,n} + x_{2,n}) \delta_n.$$

Since $x_{1,n}, x_{2,n} \le x_{\max} < 0$, the multiplier $c_n := -a(x_{1,n} + x_{2,n})$ satisfies $c_n \ge 2a(-x_{\max}) > 1 + b > 0$. Thus for every $n \in \mathbb{Z}$,

$$2a(-x_{\max}) |\delta_n| \le c_n |\delta_n| = |\delta_{n+1} - b \delta_{n-1}| \le (1 + b) M.$$

Taking the supremum over $n \in \mathbb{Z}$ yields $2a(-x_{\max}) M \le (1 + b) M$, forcing $M = 0$. Hence $x_{1,n} = x_{2,n}$ and $y_{1,n} = b x_{1,n-1} = y_{2,n}$ for all $n$. Every ergodic measure supported in $K_C$ is therefore a Dirac mass on a single fixed point, with entropy $0$. $\square$

---

## 4. Ruelle's inequality and exact projective-bundle potential on $M_2 \times \mathbb{RP}^1$

For any $\mu \in \mathcal{E}(H|_K)$ with $\operatorname{supp}(\mu) \subset K_{M_2}$, let $\chi_1(\mu) \ge \chi_2(\mu)$ be its Lyapunov exponents. Because $|\det DH(x, y)| = |-b| = 3/10 < 1$ everywhere, $\chi_1(\mu) + \chi_2(\mu) = \ln(3/10) < 0$, so $\chi_2(\mu) < 0$. By Ruelle's inequality (Ruelle 1978, Theorem 2),

$$h_\mu(H) \le \sum_{\chi_i(\mu) > 0} \chi_i(\mu) = \max(\chi_1(\mu), 0).$$

To bound $\chi_1(\mu)$ uniformly over all orbits in $K_{M_2}$, we lift the derivative cocycle $DH(x, y) = \bigl(\begin{smallmatrix} c & 1 \\ b & 0 \end{smallmatrix}\bigr)$ ($c = -2ax = -\frac{14}{5}x$, $b = \frac{3}{10}$) to the projective tangent bundle $M_2 \times \mathbb{RP}^1$. We cover $\mathbb{RP}^1$ by two closed rational charts, each subdivided into $K_{\mathrm{dir}} = 32$ closed uniform bins of width $\Delta t = 2 / K_{\mathrm{dir}} = 1/16$ ($N_K = 64$ bins total):

- **Chart H** ($d \in \{0, \dots, 31\}$): unit-x tangent representatives $v = (1, t)$ with $t \in [-1 + d\Delta t,\; -1 + (d+1)\Delta t]$, giving $DH(x) v = (c + t, b)$ and squared Euclidean expansion
  $$R_H(x, t) = \frac{\|DH(x)(1, t)\|_2^2}{\|(1, t)\|_2^2} = \frac{(c + t)^2 + b^2}{1 + t^2}.$$
- **Chart V** ($d \in \{32, \dots, 63\}$): unit-y tangent representatives $v = (s, 1)$ with $s \in [-1 + (d-32)\Delta t,\; -1 + (d-31)\Delta t]$, giving $DH(x) v = (1 + cs, bs)$ and squared Euclidean expansion
  $$R_V(x, s) = \frac{\|DH(x)(s, 1)\|_2^2}{\|(s, 1)\|_2^2} = \frac{(1 + cs)^2 + (bs)^2}{1 + s^2}.$$

Because $DH(x, y)$ depends only on $x$, there are only $662$ distinct $X_0$ columns in $M_2$. For each $(X_0, d)$, `run.py` computes in exact `fractions.Fraction` arithmetic:
1. A rigorous upper bound $M_{\mathrm{q32}}(X_0, d) = \lceil 2^{32} \bar R(X_0, d) \rceil \in \mathbb{Z}_{>0}$ by partitioning the bin interval into $8$ equal subintervals and evaluating outward rational bounds on numerator and denominator separately, guaranteeing
   $$\frac{\|DH(x) v\|_2^2}{\|v\|_2^2} \le \frac{M_{\mathrm{q32}}(X_0, d)}{2^{32}} \qquad \forall x \in B(X_0),\; \forall [v] \in \mathrm{bin}(d).$$
2. A rigorous target-bin cover $D(X_0, d) \subset \{0, \dots, 63\}$ containing **every** closed chart bin whose interval intersects the projective image $[DH(x) v]$ for any $x \in B(X_0)$ and $[v] \in \mathrm{bin}(d)$ (conservatively handling both chart transitions at $|w| = |q|$ and all closed bin boundaries).

**Projective potential telescoping.** Setting $P = 383$, $Q = 100$ ($P/Q = 3.83 < 4$), `run.py` constructs a strictly positive integer potential $\mathrm{pot}[\mu, d] \in \mathbb{Z}_{>0}$ across all $V_3 = 17{,}279 \times 64 = 1{,}105{,}856$ lifted states and independently audits the exact integer inequality

$$M_{\mathrm{q32}}(X_0(\mu), d) \cdot Q \cdot \mathrm{pot}[\nu, d'] \le 2^{32} \cdot P \cdot \mathrm{pot}[\mu, d]$$

across all $17{,}939{,}391$ lifted edges $(\mu, d) \to (\nu, d')$ ($\nu \in \mathrm{adj}_2(\mu)$, $d' \in D(X_0(\mu), d)$) via the exact factorization $\max_{\nu \in \mathrm{adj}_2(\mu),\, d' \in D} \mathrm{pot}[\nu, d'] = \max_{d' \in D}\!\left(\max_{\nu \in \mathrm{adj}_2(\mu)} \mathrm{pot}[\nu, d']\right)$.

Now take any $z_0 \in \operatorname{supp}(\mu) \subset K_{M_2}$ and any $v_0 \in \mathbb{R}^2 \setminus \{0\}$, and set $z_n = H^n(z_0) \in K_{M_2}$ and $v_n = DH^n(z_0) v_0 \ne 0$. Choosing $(\mu_n, d_n) \in M_2 \times \{0, \dots, 63\}$ covering $(z_n, [v_n])$ at each step $n \ge 0$, every transition $(\mu_n, d_n) \to (\mu_{n+1}, d_{n+1})$ is a verified lifted edge, so

$$\frac{\|v_{n+1}\|_2^2}{\|v_n\|_2^2} \le \frac{M_{\mathrm{q32}}(X_0(\mu_n), d_n)}{2^{32}} \le \frac{P}{Q} \cdot \frac{\mathrm{pot}[\mu_n, d_n]}{\mathrm{pot}[\mu_{n+1}, d_{n+1}]}.$$

Multiplying for $n = 0, \dots, k-1$ telescopes the potential ratios:

$$\|DH^k(z_0) v_0\|_2^2 \le \left(\frac{P}{Q}\right)^k \frac{\mathrm{pot}[\mu_0, d_0]}{\mathrm{pot}[\mu_k, d_k]} \|v_0\|_2^2 \le \frac{\max \mathrm{pot}}{\min \mathrm{pot}} \left(\frac{P}{Q}\right)^k \|v_0\|_2^2.$$

Since $0 < \min \mathrm{pot} \le \max \mathrm{pot} < \infty$, taking $\limsup_{k \to \infty} \frac{1}{2k} \ln(\cdot)$ gives $\chi(z_0, v_0) \le \frac{1}{2}\ln(P/Q)$ uniformly for all $z_0 \in \operatorname{supp}(\mu)$ and $v_0 \ne 0$. Therefore $\chi_1(\mu) \le \frac{1}{2}\ln(P/Q)$, hence $h_\mu(H) \le \frac{1}{2}\ln(P/Q)$ for every $\mu \in \mathcal{E}(H|_K)$, and by the variational principle

$$h_{\mathrm{top}}(H|_K) \le \frac{1}{2}\ln\!\left(\frac{383}{100}\right).$$

---

## 5. Directed-rounded logarithm and verification summary

To avoid any unverified transcendental function, `run.py` encloses both $\ln(383/100)$ and $\ln 2$ using range reduction $y = (p/q) 2^{-k} \in [3/4, 3/2]$ ($|t| = |(y-1)/(y+1)| \le 1/5$) and the monotone positive series $\operatorname{atanh}(t) = \sum_{j=0}^{N-1} t^{2j+1}/(2j+1) + R_N$ with the proved geometric tail bound $0 \le R_N \le t^{2N+1} / ((2N+1)(1 - t^2))$, evaluated at 50-digit `decimal.Decimal` precision using exclusively `+`, `-`, `*`, `/` under `ROUND_FLOOR` and `ROUND_CEILING` (`Decimal.ln` is never called). Outward ceiling quantization to 16 decimal places gives

$$\frac{1}{2}\ln\!\left(\frac{383}{100}\right) \le 0.6714324015962774 < 0.6931471805599453 \le \ln 2.$$

- **Exact scope:** `run.py` proves the upper bound $h_{\mathrm{top}}(H|_K) \le 0.6714324015962774 < \ln 2$ from scratch with zero external dependencies (pure Python stdlib, exact integer/`Fraction`/directed-`Decimal` arithmetic). The lower endpoint `0.46469` is taken from Newhouse, Berz, Grote, and Makino (2008) as permitted by the problem specification for a one-sided certified bound; the exact value of $h_{\mathrm{top}}(H|_K)$ remains open.

## References

1. M. Hénon, *A two-dimensional mapping with a strange attractor*, Commun. Math. Phys. 50 (1976) 69–77.
2. R. Devaney and Z. Nitecki, *Shift automorphisms in the Hénon mapping*, Commun. Math. Phys. 67 (1979) 137–146.
3. D. Ruelle, *An inequality for the entropy of differentiable maps*, Bol. Soc. Brasil. Mat. 9 (1978) 83–87.
4. S. Newhouse, *Entropy and volume*, Ergodic Theory Dynam. Systems 8* (1988) 283–299.
5. S. Newhouse, M. Berz, J. Grote, and K. Makino, *On the estimation of topological entropy on surfaces*, Contemp. Math. 469 (2008) 243–270.
6. P. Berger et al., *Hénon maps: a list of open problems*, arXiv:2312.03907 (2023), §7.2.1 (Question 29).
