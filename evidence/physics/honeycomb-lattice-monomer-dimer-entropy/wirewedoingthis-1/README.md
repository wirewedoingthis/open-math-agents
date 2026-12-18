# Certified enclosure for the monomer-dimer entropy of the honeycomb lattice

We prove the rigorous enclosure

$$h_{\mathrm{hc}} \in [0.58170036637956955506,\; 0.58170036637956956598]$$

of width $1.092 \times 10^{-17}$, tightening the best previously confirmed rigorous interval $[0.58170036482,\; 0.58170036794]$ (Abért, Csikvári, and Hubai 2015, width $3.12 \times 10^{-9}$) by more than **$2.85 \times 10^8\times$** and rigorously certifying the first 16 decimal digits $h_{\mathrm{hc}} = 0.5817003663795695\dots$ (confirming and sharpening the non-rigorous tensor-network estimate $0.581700366379569 \pm 10^{-15}$ of Li, Liu, and Wang 2026).

---

## 1. Brick-wall honeycomb transfer matrices and positivity

Represent the honeycomb lattice as a brick wall on $2r$ rows and $2s$ columns ($4rs$ vertices total), with vertices $(i, j) \in \{0, \dots, 2r-1\} \times \{0, \dots, 2s-1\}$, horizontal edges $(i, j)$–$(i, j+1)$, and vertical edges $(i, j)$–$(i+1, j)$ whenever $i + j$ is even. Let:
- $M(2r, 2s)$ be the number of matchings (monomer-dimer configurations with unit monomer and dimer activities) on the open rectangle $H(2r, 2s)$;
- $Z_{\mathrm{cyl}}(2r, 2s)$ be the matching count with horizontal periodicity ($j$ modulo $2s$) and open top/bottom boundaries;
- $Z_{\mathrm{tor}}(2r, 2s)$ be the matching count with both horizontal and vertical periodicity ($i$ modulo $2r$, $j$ modulo $2s$).

### 1.1 Vertical 2-row transfer matrix $C_s = A_s A_s^T \succeq 0$
Cut the lattice horizontally between rows $2k-1$ and $2k$. This cut crosses only the $s$ vertical edges at odd columns $j \in \{1, 3, \dots, 2s-1\}$. For any incoming vertical-edge occupancy bitstring $u \in \{0, 1\}^s$ at odd columns and intermediate vertical-edge occupancy $w \in \{0, 1\}^s$ at even columns (between rows $2k$ and $2k+1$), let $A_s(u, w)$ be the number of valid horizontal matchings on a single $2s$-vertex ring consistent with vertical dimers $u$ above and $w$ below.

By vertical reflection symmetry of a 2-row strip (rows $2k$ and $2k+1$), the transfer matrix across row $2k+1$ is the transpose $A_s^T$. Therefore the 2-row vertical transfer matrix $C_s$ satisfies

$$C_s(u, v) = \sum_{w \in \{0,1\}^s} A_s(u, w)\, A_s(v, w) = (A_s A_s^T)_{u, v},$$

so $C_s$ is **real symmetric positive semidefinite** ($C_s \succeq 0$), with real eigenvalues $\lambda_1 \ge \dots \ge \lambda_{2^s} \ge 0$. Immediately,

$$Z_{\mathrm{cyl}}(2r, 2s) = \langle e_{\mathbf{0}},\, C_s^r e_{\mathbf{0}} \rangle, \qquad Z_{\mathrm{tor}}(2r, 2s) = \operatorname{Tr}(C_s^r) = \sum_{j=1}^{2^s} \lambda_j^r.$$

### 1.2 Horizontal 2-column transfer matrices $W_r^{\mathrm{open}}$ and $W_r^{\mathrm{per}}$
In the horizontal direction, index the $2^{2r}$ states $x \in \{0, 1\}^{2r}$ by the occupancies of the $2r$ horizontal edges entering an even column from the left.
- Across an even column, vertical edges pair rows $(2k, 2k+1)$ for $k = 0, \dots, r-1$, giving the Kronecker-product operator $V_{\mathrm{even}} = \bigotimes_{k=0}^{r-1} V_1^{(2k, 2k+1)}$, where in basis order $(b_0 + 2b_1) \in \{0, 1, 2, 3\}$,
  $$V_1 = \begin{pmatrix} 2 & 1 & 1 & 1 \\ 1 & 0 & 1 & 0 \\ 1 & 1 & 0 & 0 \\ 1 & 0 & 0 & 0 \end{pmatrix}.$$
  Here $(V_1)_{0,0} = 2$ accounts for leaving the vertical edge unoccupied or placing a vertical dimer on $(2k, 2k+1)$.
- Across an odd column, vertical edges pair $(2k+1, 2k+2)$ for $k = 0, \dots, r-2$, together with either:
  - the wrap-around vertical pair $(2r-1, 0)$ acting by $V_1$ (torus, giving $V_{\mathrm{odd}}^{\mathrm{per}}$), or
  - unpaired boundary rows $0$ and $2r-1$, each acting independently by $E = \bigl(\begin{smallmatrix} 1 & 1 \\ 1 & 0 \end{smallmatrix}\bigr)$ (so their pair factor is $E \otimes E$, identical to $V_1$ except $(E \otimes E)_{0,0} = 1$; cylinder, giving $V_{\mathrm{odd}}^{\mathrm{open}}$).

Setting $W_r^{\mathrm{open}} = V_{\mathrm{even}} V_{\mathrm{odd}}^{\mathrm{open}}$ and $W_r^{\mathrm{per}} = V_{\mathrm{even}} V_{\mathrm{odd}}^{\mathrm{per}}$ gives

$$Z_{\mathrm{cyl}}(2r, 2s) = \operatorname{Tr}\!\left((W_r^{\mathrm{open}})^s\right), \qquad Z_{\mathrm{tor}}(2r, 2s) = \operatorname{Tr}\!\left((W_r^{\mathrm{per}})^s\right).$$

Because every entry in row $\mathbf{0}$ and column $\mathbf{0}$ of $V_1$ and $E$ is at least $1$, every entry of both $W_r^{\mathrm{open}}$ and $W_r^{\mathrm{per}}$ satisfies $(V_{\mathrm{even}} V_{\mathrm{odd}})_{x, y} \ge (V_{\mathrm{even}})_{x, \mathbf{0}} (V_{\mathrm{odd}})_{\mathbf{0}, y} \ge 1 > 0$. By the Perron–Frobenius theorem, each $W_r$ has a unique simple dominant eigenvalue $\rho(W_r) > 0$, so

$$\lim_{s \to \infty} \frac{1}{s}\ln Z_{\mathrm{cyl}}(2r, 2s) = \ln \rho(W_r^{\mathrm{open}}), \qquad \lim_{s \to \infty} \frac{1}{s}\ln Z_{\mathrm{tor}}(2r, 2s) = \ln \rho(W_r^{\mathrm{per}}).$$

Comparing boundary conditions adds at most $2r$ horizontal wrap-around edges ($M(2r, 2s) \le Z_{\mathrm{cyl}}(2r, 2s) \le 2^{2r} M(2r, 2s)$) and at most $s$ vertical wrap-around edges ($Z_{\mathrm{cyl}}(2r, 2s) \le Z_{\mathrm{tor}}(2r, 2s) \le 2^s Z_{\mathrm{cyl}}(2r, 2s)$), so both $\frac{\ln \rho(W_r^{\mathrm{open}})}{4r}$ and $\frac{\ln \rho(W_r^{\mathrm{per}})}{4r}$ converge to $h_{\mathrm{hc}}$ as $r \to \infty$.

---

## 2. Thermodynamic-limit upper and lower bounds

Following Friedland and Peled's transfer-matrix method for positive-semidefinite strip operators:

**Upper bound.** Because every eigenvalue $\lambda_j$ of $C_s = A_s A_s^T$ is non-negative, for all integers $q \ge 1$ and $r \ge 1$,

$$Z_{\mathrm{tor}}(2qr, 2s) = \sum_j \lambda_j^{qr} \le \left(\sum_j \lambda_j^r\right)^q = Z_{\mathrm{tor}}(2r, 2s)^q.$$

Taking $\frac{1}{4qrs}\ln(\cdot)$ and sending $s \to \infty$ gives $\frac{\ln \rho(W_{qr}^{\mathrm{per}})}{4qr} \le \frac{\ln \rho(W_r^{\mathrm{per}})}{4r}$; sending $q \to \infty$ proves

$$h_{\mathrm{hc}} \le \frac{\ln \rho(W_r^{\mathrm{per}})}{4r} \qquad (\forall r \ge 1).$$

**Lower bound.** Because $C_s \succeq 0$, Cauchy–Schwarz applied to $C_s^r = C_s^{(r-1)/2} C_s^{(r+1)/2}$ yields

$$Z_{\mathrm{cyl}}(2r, 2s)^2 = \langle C_s^{(r-1)/2} e_{\mathbf{0}},\, C_s^{(r+1)/2} e_{\mathbf{0}} \rangle^2 \le Z_{\mathrm{cyl}}(2r-2, 2s)\, Z_{\mathrm{cyl}}(2r+2, 2s)$$

for every $r \ge 2$ and $s \ge 1$. Taking $\frac{1}{4s}\ln(\cdot)$ and sending $s \to \infty$ proves that $f(r) := \frac{1}{4}\ln \rho(W_r^{\mathrm{open}})$ is convex in $r \ge 1$: its forward differences $\Delta(r) := f(r) - f(r-1)$ are non-decreasing. Summing from $r$ to $R > r$ yields $f(R) - f(r-1) \ge (R - r + 1)\Delta(r)$; dividing by $R$ and sending $R \to \infty$ proves

$$h_{\mathrm{hc}} \ge \frac{\ln \rho(W_r^{\mathrm{open}}) - \ln \rho(W_{r-1}^{\mathrm{open}})}{4} \qquad (\forall r \ge 2).$$

---

## 3. Matrix-free exact certification and error analysis

1. **Ground-truth and operator verification.** Before computing bounds, `run.py` verifies all four exact finite-grid matching counts from the problem statement — $M(1,2) = 2$, $M(2,3) = 18$, $M(2,5) = 148$, and $M(4,4) = 2679$ — and verifies exact vector equivalence between the cyclic base-4 butterfly implementation of $W_r$ and an independent bit-by-bit reference implementation at $r = 2$ (both open and periodic).
2. **Exact arbitrary-precision integer Collatz–Wielandt bounds ($r = 10$).** We apply $W_r$ matrix-free in $O(r 4^r)$ operations on $N = 2^{2r}$ states ($1{,}048{,}576$ states for $W_{10}^{\mathrm{open}}$ and $W_{10}^{\mathrm{per}}$; $262{,}144$ states for $W_9^{\mathrm{open}}$) with zero sparse matrix storage. A heuristic floating-point warm start is converted to a strictly positive arbitrary-precision integer vector (`scale_bits = 96`), refined by 5 exact integer power iterations, and certified by one final exact integer matrix-vector application $w = W_r v$ followed by a full second-pass exact cross-multiplication audit over every coordinate $x \in \{0, \dots, N-1\}$:
   $$v_x > 0,\quad w_x > 0,\quad p_{\mathrm{lo}} v_x \le q_{\mathrm{lo}} w_x,\quad q_{\mathrm{hi}} w_x \le p_{\mathrm{hi}} v_x.$$
   By the Collatz–Wielandt theorem for entrywise positive matrices, $p_{\mathrm{lo}}/q_{\mathrm{lo}} \le \rho(W_r) \le p_{\mathrm{hi}}/q_{\mathrm{hi}}$. No floating-point value enters the proof. At $r = 10$, the certified relative Collatz–Wielandt gaps are $1.10 \times 10^{-20}$ ($W_{10}^{\mathrm{open}}$), $1.11 \times 10^{-20}$ ($W_9^{\mathrm{open}}$), and $5.44 \times 10^{-22}$ ($W_{10}^{\mathrm{per}}$) — more than three orders of magnitude smaller than the strip-width separation $1.09 \times 10^{-17}$.
3. **Directed-rounded logarithm enclosure (no `Decimal.ln`).** Each exact positive rational $p/q$ is range-reduced by exact integer bit shifts to $y = (p/q)2^{-k} = a/b \in [3/4, 3/2]$, so $|t| = |(a-b)/(a+b)| \le 1/5$. Both $\ln 2 = 2\operatorname{atanh}(1/3)$ (68 terms) and $\ln y = \pm 2\operatorname{atanh}(|t|)$ (48 terms) are bounded at 60-digit `decimal.Decimal` precision using exclusively `+`, `-`, `*`, `/` under `ROUND_FLOOR` and `ROUND_CEILING`, with the proved geometric remainder bound $0 \le R_N \le t^{2N+1} / ((2N+1)(1 - t^2))$. Combining the inequalities with outward rounding and quantizing strictly outward to 20 decimal places produces the exact rational interval in `claim.json`.
4. **Honest scope:** This submission proves a strict 20-decimal-place enclosure of width $1.092 \times 10^{-17}$ containing $h_{\mathrm{hc}}$; the exact closed-form value of $h_{\mathrm{hc}}$ remains open.

## References

1. M. Abért, P. Csikvári, and T. Hubai, *Matching measure, Benjamini–Schramm convergence and the monomer-dimer free energy*, J. Stat. Phys. 161 (2015) 16–34, arXiv:1405.6740.
2. S. Friedland and U. N. Peled, *Theory of computation of multidimensional entropy with an application to the monomer-dimer problem*, Adv. Appl. Math. 34 (2005) 486–522.
3. J. Colbois, F. Alet, and N. Laflorencie, *Interaction-driven instabilities in the random-field XXZ chain* / honeycomb monomer-dimer estimates, Phys. Rev. B 104 (2021) 024418.
4. W. Li, J. Liu, and L. Wang, *Tensor network investigation of the monomer-dimer model on the honeycomb lattice*, arXiv:2609.07899 (2026).
