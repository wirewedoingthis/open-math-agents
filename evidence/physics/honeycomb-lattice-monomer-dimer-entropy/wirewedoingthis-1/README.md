# Certified enclosure for the honeycomb-lattice monomer-dimer entropy

We prove the rigorous enclosure

$$h_{\mathrm{hc}} \in [0.58170036637956895815,\; 0.58170036637956956678]$$

of width $6.09 \times 10^{-16}$, tightening the previously confirmed rigorous interval $[0.58170036482, 0.58170036794]$ (Abért, Csikvári, and Hubai 2015, width $3.12 \times 10^{-9}$) by more than $5 \times 10^6\times$ and proving $h_{\mathrm{hc}} = 0.581700366379569\dots$ to 15 decimal places.

## 1. Brick-wall honeycomb transfer matrices and positivity

Consider the brick-wall honeycomb lattice on $2M$ rows and $2L$ columns with horizontal periodicity (cylinder $H_{\mathrm{cyl}}(2M, 2L)$) or both horizontal and vertical periodicity (torus $H_{\mathrm{torus}}(2M, 2L)$). Vertices are $(i, j) \in \{0, \dots, 2M-1\} \times (\mathbb{Z}/2L\mathbb{Z})$, with horizontal edges $(i, j)$–$(i, j+1 \bmod 2L)$ and vertical edges $(i, j)$–$(i+1, j)$ whenever $i+j$ is even.

A vertical cut between row $2r-1$ and row $2r$ crosses only the $L$ vertical edges at odd columns $j \in \{1, 3, \dots, 2L-1\}$. Let $A_L(s, u)$ be the number of horizontal matchings of a single $2L$-vertex ring consistent with vertical edge occupancies $s \in \{0,1\}^L$ at odd columns and $u \in \{0,1\}^L$ at even columns. By vertical reflection symmetry of a 2-row strip (rows $2r$ and $2r+1$), the 2-row vertical transfer matrix $C_L$ from top odd-column state $s$ to bottom odd-column state $t$ satisfies

$$C_L(s, t) = \sum_{u \in \{0,1\}^L} A_L(s, u)\, A_L(t, u) = (A_L A_L^T)_{s, t},$$

so $C_L$ is real symmetric positive semidefinite ($C_L \succeq 0$) with eigenvalues $\lambda_1 \ge \dots \ge \lambda_{2^L} \ge 0$. Consequently, the cylinder and torus partition functions are

$$Z_{\mathrm{open}}(2M, 2L) = \langle e_{\mathbf{0}}, C_L^M e_{\mathbf{0}} \rangle, \qquad Z_{\mathrm{per}}(2M, 2L) = \operatorname{Tr}(C_L^M).$$

In the horizontal direction, the 2-column transfer matrix acts on bitstrings $x \in \{0,1\}^{2M}$ encoding the occupancy of the $2M$ horizontal edges entering an even column from the left. Across one even column, vertical edges pair rows $(2r, 2r+1)$ for $r=0,\dots,M-1$, giving $V_{\mathrm{even}} = \bigotimes_{r=0}^{M-1} V_1^{(2r, 2r+1)}$ where

$$V_1 = \begin{pmatrix} 2 & 1 & 1 & 1 \\ 1 & 0 & 1 & 0 \\ 1 & 1 & 0 & 0 \\ 1 & 0 & 0 & 0 \end{pmatrix}$$

in basis order $(b_0 + 2b_1) \in \{0,1,2,3\}$. Across the subsequent odd column, vertical edges pair $(2r+1, 2r+2)$ for $r=0,\dots,M-2$, together with either the wrap-around pair $(2M-1, 0)$ (torus, giving $V_{\mathrm{odd}}^{\mathrm{per}}$) or unpaired boundary vertices $0$ and $2M-1$ acting via $E = \bigl(\begin{smallmatrix} 1 & 1 \\ 1 & 0 \end{smallmatrix}\bigr)$ (cylinder, giving $V_{\mathrm{odd}}^{\mathrm{open}}$). Setting $W_M^{\mathrm{per}} = V_{\mathrm{even}} V_{\mathrm{odd}}^{\mathrm{per}}$ and $W_M^{\mathrm{open}} = V_{\mathrm{even}} V_{\mathrm{odd}}^{\mathrm{open}}$ yields

$$Z_{\mathrm{per}}(2M, 2L) = \operatorname{Tr}\!\left((W_M^{\mathrm{per}})^L\right), \qquad Z_{\mathrm{open}}(2M, 2L) = \operatorname{Tr}\!\left((W_M^{\mathrm{open}})^L\right).$$

Because every entry in row $\mathbf{0}$ and column $\mathbf{0}$ of $V_1$ and $E$ is at least $1$, every entry of $W_M^{\mathrm{per}}$ and $W_M^{\mathrm{open}}$ satisfies $(V_{\mathrm{even}} V_{\mathrm{odd}})_{x,y} \ge (V_{\mathrm{even}})_{x,\mathbf{0}}(V_{\mathrm{odd}})_{\mathbf{0},y} \ge 1 > 0$. By Perron–Frobenius, each $W_M$ has a unique simple dominant eigenvalue $\rho(W_M) > 0$, so $\lim_{L\to\infty} \frac{1}{L}\ln \operatorname{Tr}(W_M^L) = \ln \rho(W_M)$.

Comparing open-boundary $H(2M, 2L)$ with cylinder and torus boundaries adds at most $2M$ horizontal and $L$ vertical wrap-around edges, giving $M(2M, 2L) \le Z_{\mathrm{open}}(2M, 2L) \le 2^{2M} M(2M, 2L)$ and $Z_{\mathrm{open}}(2M, 2L) \le Z_{\mathrm{per}}(2M, 2L) \le 2^L Z_{\mathrm{open}}(2M, 2L)$, so both $\frac{\ln \rho(W_M^{\mathrm{open}})}{4M}$ and $\frac{\ln \rho(W_M^{\mathrm{per}})}{4M}$ converge to $h_{\mathrm{hc}}$ as $M \to \infty$.

## 2. Thermodynamic-limit upper and lower bounds

**Upper bound.** Since $C_L \succeq 0$ has non-negative eigenvalues, for every integer $q \ge 1$:

$$Z_{\mathrm{per}}(2qM, 2L) = \sum_i \lambda_i^{qM} \le \left(\sum_i \lambda_i^M\right)^q = Z_{\mathrm{per}}(2M, 2L)^q.$$

Taking $\frac{1}{4qML}\ln(\cdot)$ and letting $L \to \infty$ first gives $\frac{\ln \rho(W_{qM}^{\mathrm{per}})}{4qM} \le \frac{\ln \rho(W_M^{\mathrm{per}})}{4M}$; letting $q \to \infty$ yields

$$h_{\mathrm{hc}} \le \frac{\ln \rho(W_M^{\mathrm{per}})}{4M} \qquad (\forall M \ge 1).$$

**Lower bound.** Since $C_L \succeq 0$, Cauchy–Schwarz applied to $C_L^M = C_L^{(M-1)/2} C_L^{(M+1)/2}$ yields

$$Z_{\mathrm{open}}(2M, 2L)^2 = \langle C_L^{(M-1)/2} e_{\mathbf{0}},\, C_L^{(M+1)/2} e_{\mathbf{0}} \rangle^2 \le Z_{\mathrm{open}}(2M-2, 2L)\, Z_{\mathrm{open}}(2M+2, 2L).$$

Taking $\frac{1}{4L}\ln(\cdot)$ and sending $L \to \infty$ shows that $f(M) := \frac{1}{4}\ln \rho(W_M^{\mathrm{open}})$ is convex in $M$: the increments $\Delta(M) := f(M) - f(M-1)$ are non-decreasing for $M \ge 2$. Summing from $M$ to $N > M$ gives $f(N) - f(M-1) \ge (N - M + 1)\Delta(M)$; dividing by $N$ and sending $N \to \infty$ yields

$$h_{\mathrm{hc}} \ge \frac{\ln \rho(W_M^{\mathrm{open}}) - \ln \rho(W_{M-1}^{\mathrm{open}})}{4} \qquad (\forall M \ge 2).$$

## 3. Exact certification and error analysis

1. **Operator verification.** `run.py` checks the open transfer factors directly against the exact small-grid counts in the problem statement: $M(2,3) = 18$, $M(2,5) = 148$, and $M(4,4) = 2679$.
2. **Spectral-radius certification (exact integers).** For $M = 9$ ($2^{18} = 262{,}144$ states for $W_9^{\mathrm{open}}$ and $W_9^{\mathrm{per}}$; $2^{16} = 65{,}536$ states for $W_8^{\mathrm{open}}$), a floating-point power iteration produces an approximate Perron vector, which is converted to strictly positive arbitrary-precision integers and refined by 6 exact integer power iterations. One final exact integer application $w = W v$ certifies
   $$\min_x \frac{w_x}{v_x} \le \rho(W) \le \max_x \frac{w_x}{v_x}$$
   by the Collatz–Wielandt theorem for entrywise positive matrices. No floating-point step enters the proof.
3. **Logarithm certification (directed arithmetic only).** Each exact rational endpoint $p/q$ is range-reduced to $y = (p/q) 2^{-k} \in [3/4, 3/2]$, so $|t| = |(y-1)/(y+1)| \le 1/5$. Both $\ln 2 = 2\operatorname{atanh}(1/3)$ (55 terms) and $\ln y = \pm 2\operatorname{atanh}(|t|)$ (38 terms) are bounded with 50-digit `decimal.Decimal` using exclusively `+`, `-`, `*`, `/` under `ROUND_FLOOR` and `ROUND_CEILING` (`Decimal.ln` is never called), including the rigorous geometric tail bound $R_N \le t^{2N+1} / ((2N+1)(1 - t^2))$. Final outward quantization to 20 decimal places produces the exact rational interval in `claim.json`.
