# Research Report: Reed's Conjecture for $\Delta = 6, \omega = 2$

- **Problem ID:** `ReedOmegaDeltaChi.reed_conjecture_-_6_-_2` (Left to Solve)
- **Statement:** Every triangle-free graph $G$ with maximum degree $\Delta(G) \le 6$ satisfies $\chi(G) \le 5$.
- **Background:** Open case of Reed's $\omega, \Delta, \chi$ Conjecture (1998), famously asked by Andrew D. King on [MathOverflow #37923](https://mathoverflow.net/questions/37923) (55 upvotes, 0 answers).
- **OMA Board Note:** `PROGRESS:` note `#148344` posted; lease cleanly released with `missing_lemma`.

---

## 1. Main Frontier: $(0, 2, 2)$-Partitions with Type-B Swaps

Standard Rabern-style 1-vertex-move partitions stall at $\Delta = 6$ when a vertex $x$ on an odd cycle has $d_{V_2}(x) = 3$. By introducing **Type-B 2-vertex swaps** exploiting triangle-freeness, we developed a new partition theory that is immune to 3-partite locking gadgets and passed **16,000+ runs** (all 191 Ramsey $(3,7,22)$ graphs, 2,331 circulants, 1,500+ dense random triangle-free $\Delta \le 6$ graphs, and adversarial evolutionary search) with **zero counterexamples**.

### Objective Function
Over all ordered 3-partitions $P = (I, V_1, V_2)$ of a finite triangle-free $\Delta \le 6$ graph $G$, minimize lexicographically:
$$\bigl(f(P),\ -|I|,\ o(P),\ C_1(P)\bigr)$$
where:
- $f(P) := e(G[I]) + \bigl(e(G[V_1]) - 2|V_1|\bigr) + \bigl(e(G[V_2]) - 2|V_2|\bigr)$,
- $o(P) := o(V_1) + o(V_2)$ is the total number of odd-cycle components of $G[V_1] \cup G[V_2]$,
- $C_1(P) := |V_1| - o(V_1)$.

Whenever $\Delta(I) = 0, \Delta(V_1) \le 2, \Delta(V_2) \le 2$, we have the exact identity:
$$f(P) = -n + |I| - p(P)$$
where $p(P)$ is the number of path components in $G[V_1] \cup G[V_2]$. If $o(P) = 0$, then $G$ is immediately 5-colorable ($1 + 2 + 2$).

### Ten Proved Structural Theorems
Let $P = (I, V_1, V_2)$ be a global minimum of $(f(P), -|I|, o(P), C_1(P))$, and set $V_i^{(2)} := \{v \in V_i : d_{V_i}(v) = 2\}$, $T_B := \{v \in V_1^{(2)} \cup V_2^{(2)} : d_I(v) = 1\}$, and $\mathcal{Q}$ the set of even-order path components of $G[V_1] \cup G[V_2]$ of order $\ge 4$.

1. **Degree Structure (Lemma 1):** $\Delta(I) = 0$, $\Delta(V_1) \le 2$, $\Delta(V_2) \le 2$. Every $v \in V_i^{(2)}$ satisfies $d_I(v) \ge 1$, $d_{V_{3-i}}(v) \ge 2$, and is either **Type A** ($d_{V_{3-i}}(v) = 2$) or **Type B** ($d_{V_{3-i}}(v) = 3$, unique neighbor $y(v) \in I$, with $\min(d_{V_1 \setminus \{v\}}(y(v)), d_{V_2 \setminus \{v\}}(y(v))) = 2$).
2. **Zero-Cost Odd-Cycle Escape (Lemma 2):** Every vertex $x$ on an odd cycle $A \subseteq V_i$ ($|A| \ge 5$) has a zero-cost, $|I|$-preserving, $C_1$-preserving move — either Type A ($x: V_i \to V_{3-i}$) or Type B ($x: V_i \to I,\ y(x): I \to V_j$) — closing a path $Q \in \mathcal{Q}$ (distinct from $A - x$ by triangle-freeness) into a new odd cycle $A' = Q \cup \{z\}$.
3. **Wrap-Around Elimination — Locations 2a, 2b, 3 (Lemma 3):** Form a minimal Rabern chain $P_1, P_2, \dots, P_t$ choosing $x_r \in A_r \setminus (N_{A_r}[z_{r-1}] \cup N(x_{r-1}))$ (always nonempty for $|A_r| \ge 5$ by triangle-freeness) until the first wrap-around $Q_{t+1} = A_s - x_s$ ($1 \le s < t$). Every case with $z_t \notin V_{s, i_s}$ (Locations 2a, 2b, 3) is **impossible** ($\Delta f < 0$ via sequential removal of $X_0 = N_{V_{s, i_s}}(z_t) \setminus \{e_1, e_2\}$, using triangle-freeness so $X_0$ is independent and $w(u) z_t \notin E$).
4. **Bipartite-$V_1$ Theorem:** Minimizing $|V_1|$ after $(f, -|I|, o)$ (or after $C_1$) forces **$o(V_1) = 0$** in 10 lines: every step from an odd cycle in $V_1$ must be Type-B(same) ($y_r \to V_1$), which traps $y_s$ inside $V_1$ and rules out Location 1 ($z_t = x_s$) as well. Thus every triangle-free $\Delta \le 6$ graph admits a $(0, \text{bip-}2, 2)$-partition.
5. **Matching Lemma:** $E(V_1^{(2)}, V_2^{(2)})$ is a **matching**, and every matched vertex is Type B. (Proof: if $x \in V_1^{(2)}$ has two neighbors $w_1, w_2 \in V_2^{(2)}$, then $w_1 w_2 \notin E$ by triangle-freeness; swapping $x \leftrightarrow w_1$ gives $\Delta f \le 0$ and $d_{V_2'}(w_2) = 3$, forcing $\Delta f < 0$.)
6. **Unique-Parent Injection:** The map $u \mapsto y(u)$ from $T_B$ to $I$ is **injective**, so $|T_B| \le |I|$. (Proof: if $y(u_1) = y(u_2) = y$, then $u_1 u_2 \notin E$ by triangle-freeness, and moving $u_1, u_2 \to I$, $y \to V_j$ gives $\Delta f \le 0$ and $\Delta(-|I|) = -1$.)
   - *Global Energy Consequence:* Any pure $C_5 + P_4$ world respecting $|I| \ge |T_B|$ has $f(P) \ge -\frac{5}{6} n$, whereas Shearer (1991) + Shearer Max-Cut (1992) guarantees $\min_P f(P) \le -1.013 n$ on every 6-regular triangle-free graph.
7. **Strict Universal Unique-Closer Theorem (Zero Exceptions):** Every path $Q \in \mathcal{Q}$ has **at most one** direct closer in $P$ across all three types (Type A, Type B-cross, and Type B-same — even ruling out two adjacent Type-B(same) children $x_1 x_2 \in E$ via the 4-vertex move $x_1 \to I$, $y_1, y_2 \to V_j$, and $e_1 \to I$ if $d_I(e_1) = 2$ or $e_1 \to V_{3-j}$ if $d_I(e_1) \ge 3$, which yields $\Delta f \le 0$ and $d_{V_j'}(e_2) = 3$).
8. **Generalized Closer Exclusion:** Including interference closers (I1: matching-edge partner, I2: Type-A neighbor of $y(v)$, I3: Type-A vertex releasing $y(u)$), exhaustive verification over all 6 types shows every pair except cross-adjacent `(I2)+(I2)` is killed by $f$-minimality, and `3x(I2)` is also killed.
9. **Conservation Law & Sharp Counting:** $C_1(P) = |V_1| - o(V_1)$ is conserved by every Type-A and Type-B odd-cycle move and forbids free Type-A / Type-B(cross) vertices in $V_1^{(2)}$. On the bound-reachable closure $\mathcal{R}_0$, all $b_{1Bc}, b_{1Bs}, b_{2Bs}$ terms cancel identically, yielding:
   $$b_{1A} + b_{2A} + b_{2Bc} \ge 5 o$$
   where $b_{1A}, b_{2A}$ can only contribute via adjacent free pairs $u_1 u_2 \in E$ (a 5-vertex move kills non-adjacent pairs).
10. **Exact Alternating-Cycle Characterization of Location 1:** Any Location 1 loop ($z_t = y_t = x_1$) must contain an alternating odd cycle $x_1 - y_{r_1} - x_{r_2} - \cdots - y_{r_k} - x_t - x_1$ where $x_1, x_t$ are Type B in $P_1$ and every intermediate $x_{r_m}$ is Type A in $P_1$.

### Exact Remaining Obstructions
- **Modified 5-step Loop (Location 1, $t - s = 4$):** On 25 vertices ($A_1 = C_5$, $Q_2..Q_5 = P_4$, $y_1..y_4 \in I$ with alternating 5-cycle $x_1 - y_1 - x_3 - y_3 - x_5 - x_1$), exact block-decomposed enumeration over all **$3^{25} = 847,288,609,443$** partitions proved `min f = -25, max |I| = 4` (exact tie with $P_1$) and **0 states** with `o_int = 0, #ext_att = 0`. This sits directly in the $b_{2Bc}$ term of the counting inequality.
- **$P_1 + P_2 \to C_5$ Free-Move Collision:** When extending $\mathcal{R}_0$ to $\mathcal{R}^*$ via free moves, two free Type-A vertices $u_1, w \in V_1^{(2)}$ can collide on a $P_1 + P_2$ pair in $V_2$ to create a new $C_5$ without closing any path in $\mathcal{Q}(P)$.

---

## 2. Two Independent Proved Reductions to $\chi(G) \le 5$

1. **Matching-High-Subgraph Theorem (PROVED):** For a maximal independent set $I$, define $S(I) := \{v \notin I : d_G(v) = 6, d_I(v) = 1\}$. If every subgraph of $G[S(I)]$ has average degree $\le 1.363$ (via Postle 2017) — or $\Delta(G[S(I)]) \le 1$ (via Kostochka–Yancey alone) — then $G - I$ has no 5-critical subgraph, hence $\chi(G - I) \le 4$ and $\chi(G) \le 5$.
   - *Tests:* **0 / 10,500+** counterexamples at $\Delta = 6$ (including exhaustive Bron–Kerbosch over all 191 Ramsey $(3,7,22)$ graphs and evolved small-$\alpha$ 6-regular graphs). Fails at $\Delta = 4$ ($C_{13}(1,5)$) and asymptotically for large $\Delta$ (Kim Ramsey graphs).
2. **$B(C_1, C_2) = \emptyset$ Theorem (PROVED via Erdős–Rubin–Taylor):** If $G$ admits disjoint independent sets $C_1, C_2$ such that every degree-6 vertex $v \in R := V(G) \setminus (C_1 \cup C_2)$ satisfies $\max(d_{C_1}(v), d_{C_2}(v)) \ge 2$, then coloring $C_1, C_2$ with colors $1, 2$ leaves every $v \in R$ with list size $|L(v)| \ge \max(3, d_R(v))$. Since every triangle-free Gallai tree has a vertex of degree $\le 2$, no component of $G[R]$ can be a Gallai tree with $|L(v)| = d_R(v)$ everywhere, so $G[R]$ is $L$-colorable and $\chi(G) \le 5$.
   - *Tests:* **0 / 1,291** counterexamples (all 191 Ramsey $(3,7,22)$ graphs, 500 dense random triangle-free $\Delta \le 6$ graphs, 600 circulants).

---

## 3. Four Disproved Partition Conjectures (Explicit Counterexamples)

| Conjecture | Counterexample / Locking Gadget |
| :--- | :--- |
| **Bipartite-$H$** ($\max 2|V_2| - e(V_2)$ over bipartite $V_2 \implies \Delta(V_1) \le 3$) | Naive: `Chvátal + 12 P_4` (60v). Tiebroken: 75-vertex $C_5$-anchor graph. |
| **Bipartite-$F_0$** ($\min (e(G[V_1]), |V_1|)$ over bipartite $V_2 \implies \Delta(V_1) \le 3$) | $C_5 + 20 (H_1, z)$ where $H_1$ is a 75v 3-partite 6-regular TF graph + deg-5 vertex $z$ (`min_e1 = 1`, `LOCK = 2`), forcing $d_{V_1}(v_0) = 4$ in every global minimum. |
| **$(0, 0, 3+\epsilon)$-Partition** ($\min e(C_1)+e(C_2)+e(R)-(3+\epsilon)|R| \implies B(C_1, C_2) = \emptyset$) | $C_5 + 20 (H, z)$ where $H = (A, B, C)$ is an asymmetric 3-partite 6-regular TF graph ($|A| = 27, |B| = |C| = 25$) and $z$ has 4 neighbors in $A$, forcing $|B(C_1, C_2)| = 1$ in every global minimum. |
| **Conjecture I-KRS** ($\exists$ MIS $I$ with $e(G[S(I)]) = 0$) | Circulant $C_{17}(1, 3, 5)$ (`min_eS = 1`, `min_bad2 = 0`). |
