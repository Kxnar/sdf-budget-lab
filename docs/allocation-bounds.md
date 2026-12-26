# Fixed-Tree Octree Allocation: Optimality Bounds, Supernode Condensation, and Failure Regimes

In the frozen [fixed-candidate allocation study](allocation-study.md), unit-cost
1-step greedy splitting matched the exact $O(N K^2)$ tree-knapsack dynamic
program across all **216 of 216** evaluated shape/seed/budget pairs (36
development, 180 held-out), while a synthetic depth-3 fixture (`unlock()` in
`tests/test_allocation.cpp`) demonstrated that greedy can lose (SSE 15 vs exact
SSE 9 at $K = 3$).

This document provides:
1. A sufficient condition for greedy optimality and a family of counterexamples.
2. An exact $O(N \log N)$ **Horn (1972) / Sidney (1975) / BFOS** supernode
   condensation algorithm that constructs the exact lower convex hull of the
   discrete optimal loss curve $D_{\le}(r, k)$ for **all** budgets $k$
   simultaneously, yielding an $O(N \log N)$ Lagrangian lower bound $L_{\mathrm{LB}}(K)$,
   an a-posteriori optimality certificate, a sharp integrality gap bound, and a
   fast `gittins_allocate` solver.
3. A read-only post-evaluation audit of all 54 frozen trees (216 budget points)
   in `docs/allocation-v1/evidence.zip`.
4. Post-evaluation geometric stress experiments (development and synthetic shapes
   only; zero held-out tuning) identifying real analytic SDF regimes where greedy
   genuinely loses to exact DP on pure SSE, variational CVaR excess, sign-penalized
   SSE, and wrong-sign losses.
5. Interleaved wall-clock scaling measurements comparing $O(N \log N)$ condensation
   against $O(N K^2)$ exact DP at depths 4 and 5 across budgets 4 KiB to 128 KiB.

---

## 1. Problem Formulation

Let $T = (V, E, r)$ be a rooted full octree with root $r = 0$, internal node set
$I \subset V$ ($|I| = (|V| - 1)/8$), and terminal leaf set $V \setminus I$. Each
node $v \in V$ carries an additive fitting loss $L(v) \in \mathbb{R}$ evaluated on
the routed fitting samples inside $v$'s cell.

A feasible pruning using at most $K$ unit-cost splits is an **ancestor-closed**
(rooted) subset $S \subseteq I$ with $|S| \le K$: if $v \in S$ and $v \neq r$,
then $\mathrm{parent}(v) \in S$. Define the **marginal split gain** of each
internal node $v \in I$ by

$$g(v) = L(v) - \sum_{c=0}^{7} L(\mathrm{child}_c(v)).$$

By induction on $|S|$, leaf losses telescope along the selected internal nodes:

$$\mathrm{Loss}(S) = L(r) - \sum_{v \in S} g(v).$$

Hence minimizing $\mathrm{Loss}(S)$ over ancestor-closed subsets of size at most
$K$ is equivalent to precedence-constrained unit-cost maximization on a rooted
tree:

$$D_{\le}(r, K) = \min_{\substack{S \subseteq I \text{ ancestor-closed} \\ |S| \le K}} \mathrm{Loss}(S) = L(r) - \max_{\substack{S \subseteq I \text{ ancestor-closed} \\ |S| \le K}} \sum_{v \in S} g(v).$$

Its natural linear programming (LP) relaxation replaces $x \in \{0, 1\}^{|I|}$
with $x \in [0, 1]^{|I|}$ subject to $x_v \le x_{\mathrm{parent}(v)}$ for all
$v \in I \setminus \{r\}$ and $\sum_{v \in I} x_v \le K$.

---

## 2. Main Theorems

The theorems use exact real arithmetic. A breakpoint here includes any recorded block
endpoint, even on a straight segment. Budgets beyond the final endpoint also have
an exact optimum on the flat tail. The implementations use floating point. Rounding
can change gain order, ties and even the sign of a tiny bound gap. The reported
checks use tolerances and do not provide rigorous interval enclosures.

### Theorem 1 (Monotone-Gain Sufficiency)

Suppose $g(v) \le g(\mathrm{parent}(v))$ for every internal edge $(p, v)$ with
$p, v \in I$. Then for every integer budget $K \ge 0$:

1. 1-step greedy (with best-prefix retention, or stopping once the maximum
   frontier gain is $\le 0$) attains the global optimum $D_{\le}(r, K)$.
2. Under ancestor-first tie-breaking, every supernode block produced by
   condensation has size 1, every integer budget is a block endpoint or on the flat tail,
   and $L_{\mathrm{LB}}(K) = D_{\le}(r, K)$.

**Proof.** Order all internal nodes with $g(v) > 0$ by non-increasing gain
$g(v_1) \ge g(v_2) \ge \dots \ge g(v_q) > 0$, breaking ties in topological
parent-before-child order (automatically satisfied by DFS-preorder node indices
since $\mathrm{parent}(v) < v$). For any $k \le \min(K, q)$, the prefix
$S_k^* = \{v_1, \dots, v_k\}$ is ancestor-closed because every ancestor $p$ of
$v_i$ has $g(p) \ge g(v_i) > 0$ and precedes $v_i$ in the ordering. Because
$S_k^*$ maximizes $\sum_{v \in S} g(v)$ over *all* subsets of $I$ of size at most
$k$ (ignoring precedence), it is optimal at budget $k$. Taking $k = \min(K,q)$
also solves budget $K$, since additional gains are non-positive.
At step $t$ of 1-step greedy, every unselected node $u$ has a unique highest
unselected ancestor $a$ on the current frontier with $g(a) \ge g(u)$ by
transitivity along the path $a \leadsto u$. Thus the frontier maximum always
equals the global maximum among remaining unselected nodes, so greedy selects
a maximizing prefix, equal to $S_{\min(K, q)}^*$ under the same tie rule.
Best-prefix retention discards subsequent non-positive steps. In condensation, whenever a node $v$ is popped
at the heap maximum, its parent $p$ has $g(p) \ge g(v)$ and smaller index, so
$p$ was already popped and selected as a singleton; no merges occur. $\square$

---

### Theorem 2 (Gittins / Sidney Supernode Condensation and Exact Lower Convex Hull)

Initialize each internal node $v \in I$ as a singleton active block $C = \{v\}$
with sum $g(C) = g(v)$, size $|C| = 1$, average gain $\bar{g}(C) = g(C)/|C|$,
and top node $\mathrm{top}(C) = v$. Repeatedly pop an active block $C$
maximizing $\bar{g}(C)$ (breaking ties by smaller $\mathrm{top}(C)$):
- Stop if $\bar{g}(C) \le 0$.
- If $\mathrm{top}(C) = r$ or $\mathrm{parent}(\mathrm{top}(C))$ is already
  selected, **select** $C$ as the next block $B_m$ and mark all nodes in $C$
  selected.
- Otherwise, **merge** $C$ into the active block $P$ containing
  $\mathrm{parent}(\mathrm{top}(C))$ ($P \leftarrow P \cup C$, preserving
  $\mathrm{top}(P)$) and re-insert $P$ with updated average gain $\bar{g}(P)$.

Let the selected blocks be $B_1, \dots, B_r$ with averages $\lambda_m = \bar{g}(B_m)$,
cumulative sets $S_m = \bigcup_{j=1}^m B_j$, and breakpoints $K_m = |S_m|$
($S_0 = \emptyset, K_0 = 0$). Then:

1. **Monotone Gittins indices:** $\lambda_1 \ge \lambda_2 \ge \dots \ge \lambda_r > 0$.
2. **Exact Lagrangian optimality:** For every $m \in \{0, \dots, r\}$ and every
   $\lambda \in [\lambda_{m+1}, \lambda_m]$ (with $\lambda_0 = +\infty$,
   $\lambda_{r+1} = 0$), $S_m$ maximizes $\Phi_\lambda(S) = \sum_{v \in S}(g(v) - \lambda)$
   over all ancestor-closed subsets $S \subseteq I$.
3. **Exact breakpoints and lower convex hull:** $D_{\le}(r, K_m) = \mathrm{Loss}(S_m)$
   for every $m \in \{0, \dots, r\}$, $D_{\le}(r, K) = \mathrm{Loss}(S_r)$ for
   all $K \ge K_r$, and the piecewise-linear interpolant through
   $\{(K_m, \mathrm{Loss}(S_m))\}_{m=0}^r$ (flat for $K \ge K_r$) equals the
   exact lower convex hull of $\{(k, D_{\le}(r, k))\}_{k=0}^{|I|}$ and the exact
   LP relaxation optimum.
4. **Complexity:** Implemented with a lazy binary max-heap, union-by-size DSU
   with path compression, and $O(1)$ singly-linked block concatenation, the
   algorithm runs in $O(N \log N)$ time and $O(N)$ memory.

**Proof.** Let $\mu_{\mathrm{heap}}$ denote the maximum average gain among all
currently active blocks. When $C$ with $\bar{g}(C) = \mu_{\mathrm{heap}}$ is
selected, $\mu_{\mathrm{heap}}$ cannot increase; when $C$ merges into $P$ (which
has $\bar{g}(P) \le \mu_{\mathrm{heap}}$), the weighted average satisfies
$\bar{g}(P \cup C) \le \mu_{\mathrm{heap}}$. Thus $\mu_{\mathrm{heap}}$ is
monotonically non-increasing, proving (1).

We maintain the **Strong Cohesion Invariant**: for every active block $P$ and
every non-empty proper ancestor-closed subset $A \subsetneq P$ (closed relative
to $\mathrm{top}(P)$), its complement satisfies $\bar{g}(P \setminus A) \ge \mu_{\mathrm{heap}}$.
- *Base case:* Singletons have no non-empty proper subset.
- *Monotonicity:* Decreasing $\mu_{\mathrm{heap}}$ preserves the inequality for
  all untouched blocks.
- *Merge step:* Suppose $C$ with $\bar{g}(C) = \mu_{\mathrm{heap}}$ merges into
  $P$ to form $P' = P \cup C$, and let $\emptyset \neq A \subsetneq P'$ be
  ancestor-closed in $P'$. Put $A_P = A \cap P$ (non-empty and ancestor-closed
  in $P$) and $A_C = A \cap C$ (ancestor-closed in $C$). Then
  $P' \setminus A = (P \setminus A_P) \sqcup (C \setminus A_C)$. If
  $P \setminus A_P \neq \emptyset$, then $A_P \subsetneq P$ and the invariant on
  $P$ yields $\bar{g}(P \setminus A_P) \ge \mu_{\mathrm{heap}}$. If
  $C \setminus A_C \neq \emptyset$, then either $A_C = \emptyset$ (so
  $\bar{g}(C \setminus A_C) = \bar{g}(C) = \mu_{\mathrm{heap}}$) or
  $\emptyset \neq A_C \subsetneq C$ (so the invariant on $C$ yields
  $\bar{g}(C \setminus A_C) \ge \mu_{\mathrm{heap}}$). Hence
  $\bar{g}(P' \setminus A) \ge \mu_{\mathrm{heap}}$, completing the induction.

Now fix $m \in \{0, \dots, r\}$, $\lambda \in [\lambda_{m+1}, \lambda_m]$, and
any ancestor-closed $S \subseteq I$. Write

$$\Phi_\lambda(S) - \Phi_\lambda(S_m) = \sum_{v \in S \setminus S_m} (g(v) - \lambda) - \sum_{v \in S_m \setminus S} (g(v) - \lambda).$$

- For each selected block $B_j$ ($1 \le j \le m$), $A_j = S \cap B_j$ is
  ancestor-closed in $B_j$. When $B_j$ was selected, $\mu_{\mathrm{heap}} = \lambda_j \ge \lambda$,
  so either $B_j \setminus A_j = \emptyset$ or $\bar{g}(B_j \setminus A_j) \ge \lambda_j \ge \lambda$.
  Summing over $j \le m$ gives $\sum_{v \in S_m \setminus S}(g(v) - \lambda) \ge 0$.
- Consider the heap **just before the next selection**, after any intervening
  merges, including initial merges when $m=0$. If $m=r$, use the stopping state
  with an empty heap or non-positive maximum. Merges preserve the union of active
  blocks. Thus $\mathcal{C}_{\mathrm{rem}}$ still partitions $I \setminus S_m$,
  and now each $\bar{g}(C) \le \lambda_{m+1} \le \lambda$.
  For every non-empty proper ancestor-closed $A_C \subsetneq C$, the invariant
  gives $\bar{g}(C \setminus A_C) \ge \bar{g}(C)$, which rearranges to
  $\bar{g}(A_C) \le \bar{g}(C) \le \lambda$. Since $S \cap C$ is ancestor-closed
  in $C$, every $C \in \mathcal{C}_{\mathrm{rem}}$ contributes
  $\sum_{v \in S \cap C}(g(v) - \lambda) \le 0$.

Therefore $\Phi_\lambda(S) \le \Phi_\lambda(S_m)$, proving (2). At $K = K_m$,
applying (2) with $\lambda = \lambda_{m+1}$ to
any ancestor-closed $S$ with $|S| \le K_m$ gives
$\sum_{v \in S} g(v) \le \sum_{v \in S_m} g(v) - \lambda(K_m - |S|) \le \sum_{v \in S_m} g(v)$,
so $S_m$ is exactly optimal at $K_m$. For $K \ge K_r$, $\lambda = 0$ shows $S_r$
maximizes $\sum_{v \in S} g(v)$ unconditionally. For a fractional feasible vector $x$,
each threshold set $\{v:x_v\ge t\}$ for $0<t\le1$ is ancestor-closed. Integrating
(2) over $t$ extends its supporting-line inequality to $x$. Between successive
endpoints, mixing their indicator vectors to give total weight $K$ attains this
line at $\lambda=\lambda_{m+1}$. The last indicator suffices on the flat tail.
This proves both the LP and convex-hull claims. Each merge or selection reduces
the active count by one. Including stale entries there are at most $2|I|$ pushes
and pops each. Linear total list traversal and amortized union-find costs give
$O(N\log N)$ total time and $O(N)$ space. $\square$

---

### Theorem 3 (Lagrangian A-Posteriori Gap and Sharp Integrality Bound)

For any integer split budget $K \ge 0$, define

$$L_{\mathrm{LB}}(K) = \begin{cases} \mathrm{Loss}(S_m) - (K - K_m)\lambda_{m+1}, & \text{if } K_m \le K < K_{m+1} \text{ for some } 0 \le m < r, \\ \mathrm{Loss}(S_r), & \text{if } K \ge K_r. \end{cases}$$

Then:
1. **Universal lower bound:** $L_{\mathrm{LB}}(K) \le D_{\le}(r, K)$ for all $K \ge 0$,
   with equality whenever $K = K_m$ or $K \ge K_r$.
2. **A-posteriori certificate:** For any feasible ancestor-closed solution $S$
   with $|S| \le K$,
   $$0 \le \mathrm{Loss}(S) - D_{\le}(r, K) \le \mathrm{Loss}(S) - L_{\mathrm{LB}}(K).$$
3. **A-priori integrality gap bound:** For $K_m \le K < K_{m+1}$,
   $$0 \le D_{\le}(r, K) - L_{\mathrm{LB}}(K) \le (K - K_m)\lambda_{m+1} \le (|B_{m+1}| - 1)\lambda_{m+1}.$$
   The same upper bound holds for `gittins_allocate(tree, bytes)` since it always
   retains a feasible solution with loss $\le \mathrm{Loss}(S_m)$.
4. **Sharpness:** For any block size $b \ge 2$ and $M > 0$, a chain of $b - 1$
   zero-gain internal nodes above a single internal node of gain $M$ yields
   $K_1 = b$, $\lambda_1 = M/b$, and at $K = b - 1$:
   $$D_{\le}(r, b - 1) - L_{\mathrm{LB}}(b - 1) = (b - 1)\frac{M}{b} = (|B_1| - 1)\lambda_1.$$

**Proof.** For $K_m \le K < K_{m+1}$ and any ancestor-closed $S$ with $|S| \le K$,
Theorem 2(2) with $\lambda = \lambda_{m+1} > 0$ gives
$\sum_{v \in S} g(v) - \lambda_{m+1} K \le \Phi_{\lambda_{m+1}}(S) \le \Phi_{\lambda_{m+1}}(S_m) = \sum_{v \in S_m} g(v) - \lambda_{m+1} K_m$,
hence $\mathrm{Loss}(S) \ge \mathrm{Loss}(S_m) - (K - K_m)\lambda_{m+1} = L_{\mathrm{LB}}(K)$.
This proves (1) and (2). Because $S_m$ is feasible at budget $K \ge K_m$,
$D_{\le}(r, K) \le \mathrm{Loss}(S_m)$, so
$D_{\le}(r, K) - L_{\mathrm{LB}}(K) \le \mathrm{Loss}(S_m) - L_{\mathrm{LB}}(K) = (K - K_m)\lambda_{m+1} \le (|B_{m+1}| - 1)\lambda_{m+1}$,
proving (3). In (4), no ancestor-closed set of size $\le b - 1$ can include the
depth-$(b-1)$ gain-$M$ node, so $D_{\le}(r, b - 1) = L(r)$ while
$L_{\mathrm{LB}}(b - 1) = L(r) - (b - 1)M/b$. $\square$

---

### Theorem 4 (Adversarial Greedy Unboundedness and Lookahead Horizon Barrier)

- *Boundary note ($d \le 2$):* On any depth-2 tree, negative-step-permitting
  `lookahead_allocate(horizon=1, best_prefix=true)` is exact (splitting the root
  exposes all 8 remaining internal nodes without further precedence constraints).
  A greedy policy that stops at non-positive gain can fail at $d = 2$ (when $g(r) < 0$
  and a child has gain $M > -g(r)$).
- *General horizon barrier ($d \ge 3$):* For every tree depth $d \ge 3$, every
  lookahead horizon $1 \le h \le d - 1$, constants $0 < \eta < \varepsilon / 2 < 1/2$,
  and every $M > \max(1,d\varepsilon)$, there exists a depth-$d$ octree with
  non-negative node losses such that at budget $K = d$:
  1. Exact DP, `gittins_allocate`, and $L_{\mathrm{LB}}(d)$ all achieve exact
     loss $1$.
  2. The gain-per-split bundle rule used by `lookahead_allocate(horizon=h, best_prefix=true)`
     with $1 \le h \le d - 1$ achieves loss $M + 2 - \varepsilon$, giving an
     unbounded suboptimality ratio $M + 2 - \varepsilon \to \infty$ as $M \to \infty$.

The construction describes the mathematical rule for arbitrary depth and horizon.
The C++ builder limits depth to five and the allocator limits the horizon to 64.

**Proof.** Set all node losses to $0$ except:
- Root $r$: $L(r) = M + 2 - \eta$.
- Trap chain $a_1 \to a_2 \to \dots \to a_{d-1}$ (depths $1$ through $d - 1$,
  with leaf child $a_d$ at depth $d$): $L(a_1) = \dots = L(a_{d-1}) = M + 1$
  and $L(a_d) = 0$.
- Decoy child $b_1$ (sibling of $a_1$ at depth $1$) and a chain of
  descendants through a terminal leaf $b_d$: $L(b_1) = 1$ and
  $L(b_2) = \dots = L(b_d) = 1 - \varepsilon$. Thus no subsequent split
  of the decoy can recover its residual loss.

The nonzero gains are $g(r) = -\eta$, $g(a_{d-1}) = M + 1$, and $g(b_1) = \varepsilon$.
- At $K = d$, splitting $S^* = \{r, a_1, \dots, a_{d-1}\}$ uses $d$ splits and
  achieves loss $L(b_1) = 1$.
- For $h = 1$: the root is split first ($1$ split, remaining budget $d - 1$),
  exposing the two relevant frontier nodes $\{a_1, b_1\}$ with $g(a_1) = 0 < \varepsilon = g(b_1)$.
  Greedy commits $b_1$, leaving $d - 2$ splits—insufficient to reach $a_{d-1}$
  (which needs $d - 1$ splits along $a_1 \leadsto a_{d-1}$). Loss is
  $M + 2 - \varepsilon$.
- For $2 \le h \le d - 1$: any bundle rooted at $r$ of size $k \le h \le d - 1$
  cannot contain all $d$ nodes of $S^*$. Its maximum gain is $\varepsilon - \eta > 0$
  (attained by $\{r, b_1\}$ of size $k = 2$), whose per-split score
  $(\varepsilon - \eta)/k$ is uniquely maximized at $k = 2$. Lookahead-$h$
  immediately commits $\{r, b_1\}$, leaving $d - 2$ splits and trapping the
  solver at loss $M + 2 - \varepsilon$. For both cases the decoy prefix beats
  the unsplit root since $\varepsilon>\eta$. Without the complete trap chain no
  feasible solution can do better than that prefix, so $S^*$ is optimal.
- Under Gittins condensation, $a_{d-1}$ merges upward through $a_{d-2}, \dots, a_1$
  to form $\{a_1, \dots, a_{d-1}\}$ with average $(M + 1)/(d - 1) > \varepsilon$
  (since $M>d\varepsilon$), which merges into $r$ to form
  $B_1 = \{r, a_1, \dots, a_{d-1}\}$ of size $d$ and average
  $(M + 1 - \eta)/d > \varepsilon$. Thus $K_1 = d$ is an exact breakpoint and
  `gittins_allocate` selects $S^*$ with loss $1$. $\square$

---

## 3. Part A: Post-Evaluation Audit of Frozen `allocation-v1`

Reading `docs/allocation-v1/evidence.zip` strictly read-only (54 depth-4 trees,
31,590 internal nodes, 216 case/seed/budget pairs; cross-checked against the C++
executable on all non-monotone trees and development seed 0):

- **Gain monotonicity:** **52 of 54** trees satisfy $g(v) \le g(\mathrm{parent}(v)) + 10^{-12}$
  on every internal edge. Only **2 of 54** trees have genuine increasing-gain
  edges (matching the 2 edges and 53 negative-gain nodes reported in
  [allocation-study.md](allocation-study.md)):
  - `torus_translation` (heldout, seed 0): 1 increasing-gain edge,
    `max_upward_jump = 0.01300`, `max_block_size = 2`.
  - `gap_translation` (heldout, seed 1): 1 increasing-gain edge,
    `max_upward_jump = 0.000245`, `max_block_size = 2`.
- **Noise-floor merges:** Under exact IEEE-754 comparison (`tol = 0` inside
  condensation), 7 additional `box_*` trees form multi-node blocks
  (`max_block_size` in $\{2, \dots, 6\}$) strictly at floating-point noise-floor
  gains $\le 1.7 \times 10^{-15}$ on nearly planar faces—well beyond the 32 KiB
  split cap ($K \le 113$).
- **Numerical cross-check:** All 216 budgets passed the computed breakpoint
  test. The maximum observed `greedy_best - L_LB` was `1.73e-12`. The audit
  compares the hull with stored DP results using $10^{-10}(1+|D|)$ tolerance.

Per-tree diagnostics and budget comparisons are saved in
[v1_tree_diagnostics.csv](allocation-bounds/v1_tree_diagnostics.csv) and
[v1_budget_audit.csv](allocation-bounds/v1_budget_audit.csv).

---

## 4. Part B: Geometric Failure Regimes (Development & Synthetic Stress Analysis)

> **Protocol note:** All experiments in this section are post-evaluation stress
> analyses on development and synthetic analytic shapes (`torus`, `thin_box`,
> `double_sphere` at features $\{0.008, 0.012, 0.02, 0.04\}$, centered and
> off-center shifts $(0.19, -0.23, 0.17)$ and $(0.31, -0.29, 0.27)$, depths 4
> and 5, sampling pools `mixed`, `uniform`, and `near80`). No held-out rows from
> `fixtures/allocation_cases.csv` were tuned or modified.

### Geometric Mechanism

When a thin sub-cell feature (such as a narrow gap between two spheres, a thin
plate, or a thin torus tube) lies inside a coarse cell without aligning with
coarse corners, trilinear float32 interpolation at the parent can have poor or
one-sided corner values. Splitting the parent once can introduce intermediate
corners that yield small, zero, or negative marginal gain ($g(p) \le 0$) while
creating a child cell whose corners finally bracket the thin feature and unlock
a large downstream reduction ($g(v) \gg g(p)$). This effect intensifies at
depth 5 (deeper octree resolution relative to feature width) and under
non-smooth additive objectives (`wrong_sign`, `sse_sign = SSE + 0.0025 * wrong_sign`,
and Rockafellar-Uryasev `cvar_excess` $\sum \max(0, |e| - \tau)$ with
$\tau = \mathrm{feature}$).

### Aggregate Results Across 1,116 Stress Evaluations

Summary from [stress_summary.csv](allocation-bounds/stress_summary.csv) (57
trees $\times$ 4 objectives across budgets 2 KiB–32 KiB at depth 4 and 4 KiB–32 KiB
at depth 5):

| Objective | Depth | Trees (Non-Monotone) | Max Block | Budget Cases | Greedy Suboptimal | Max Greedy Rel. Gap | LA-2 / LA-4 / LA-8 Closure | Gittins Suboptimal | Gittins Closure |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `sse` | 4 | 51 (2) | 5 | 255 | 0 | 0.00% | — | 0 | — |
| `sse` | 5 | 6 (4) | 10 | 24 | **1** | **8.47%** | 100.0% / 100.0% / 100.0% | **0** | **100.0%** |
| `cvar_excess` | 4 | 51 (1) | 2 | 255 | 0 | 0.00% | — | 0 | — |
| `cvar_excess` | 5 | 6 (3) | 3 | 24 | **1** | **13.91%** | 100.0% / 100.0% / 100.0% | **0** | **100.0%** |
| `sse_sign` | 4 | 51 (2) | 5 | 255 | 0 | 0.00% | — | 0 | — |
| `sse_sign` | 5 | 6 (4) | 10 | 24 | **4** | **5.78%** | 99.2% / 99.2% / 99.2% | **2** | **99.0%** |
| `wrong_sign` | 4 | 51 (27) | 17 | 255 | **119** | **209.09%** | 83.0% / 98.8% / 99.5% | **23** | **87.9%** |
| `wrong_sign` | 5 | 6 (2) | 21 | 24 | **8** | **63.24%** | 88.6% / 96.3% / 100.0% | **3** | **95.4%** |

### Representative Real Geometric Failure Cases

Selected rows from [stress_failures.csv](allocation-bounds/stress_failures.csv)
(all 133 failing cases across `double_sphere`, `thin_box`, and `torus` are
recorded in that CSV):

| Case | Objective | Budget ($K$) | Exact DP | Greedy Best | Greedy Rel. Gap | LA-2 / LA-4 | Gittins | $L_{\mathrm{LB}}(K)$ | Max Block |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `double_sphere_f12_shifted_d5_mixed` | `sse` | 32 KiB (113) | 0.13513 | 0.14657 | **+8.47%** | 0.13513 / 0.13513 | **0.13513** | 0.13513 | 5 |
| `double_sphere_f12_shifted_d5_mixed` | `cvar_excess` | 32 KiB (113) | 5.1637 | 5.8820 | **+13.91%** | 5.1637 / 5.1637 | **5.1637** | 5.1637 | 3 |
| `double_sphere_f12_shifted_d5_mixed` | `sse_sign` | 32 KiB (113) | 1.83096 | 1.93682 | **+5.78%** | 1.83172 / 1.83172 | **1.83203** | 1.83054 | 5 |
| `double_sphere_f12_shifted_d4_uniform` | `wrong_sign` | 4 KiB (13) | 22 | 68 | **+209.09%** | 22 / 22 | **22** | 22.00 | 6 |
| `double_sphere_f12_shifted_d5_mixed` | `wrong_sign` | 32 KiB (113) | 457 | 746 | **+63.24%** | 488 / 477 | **457** | 457.00 | 21 |
| `thin_box_f20_centered_d4_mixed` | `wrong_sign` | 16 KiB (56) | 256 | 279 | **+8.98%** | 256 / 256 | **256** | 256.00 | 7 |
| `torus_f40_centered_d4_mixed` | `wrong_sign` | 8 KiB (28) | 759 | 777 | **+2.37%** | 759 / 759 | **759** | 759.00 | 6 |

Key observations:
- **Pure SSE genuinely fails on real geometry** at depth 5
  (`double_sphere_f12_shifted_d5_mixed`, +8.47% greedy loss penalty, 154
  increasing-gain edges, `max_block_size = 5`), where both `L_LB(113)` and
  `gittins_allocate` agree with DP to the audit tolerance.
- **Sign-based objectives trigger frequent, large greedy traps** across all three
  analytic shapes (up to +209.1% relative error at depth 4 and +289 extra wrong
  signs at depth 5, defeating even horizon-2 and horizon-4 lookahead on
  `double_sphere_f12_shifted_d5_mixed` where `gittins_allocate` hits exact DP).
- All 1,116 rows passed the following check within $10^{-9}(1+|D|)$
  $L_{\mathrm{LB}}(K) \le D_{\le}(r, K) \le \mathrm{Loss}(S_{\mathrm{gittins}}) \le L_{\mathrm{LB}}(K) + \mathrm{IntegralityBound}(K)$,
  with equality to that tolerance at every computed breakpoint (211/255 on depth-4 `wrong_sign`,
  20/24 on depth-5 `wrong_sign`, 24/24 on depth-5 `sse` and `cvar_excess`).

---

## 5. Part C: Runtime Scaling ($O(N \log N)$ vs $O(N K^2)$)

Interleaved 9-round measurements (3 warmup passes, cyclic method ordering per
round, serialized under `run_with_bench_lock.py` on Windows x64 / MSVC 19.44
Release, `torus` `feature = 0.02`, 4,096 mixed fitting samples; full data in
[timing_summary.csv](allocation-bounds/timing_summary.csv)):

| Depth ($N$, $|I|$) | Budget ($K$) | `convex_hull` Median [IQR] (ms) | `gittins` Median [IQR] (ms) | `greedy_best` Median [IQR] (ms) | `exact_dp` Median [IQR] (ms) | DP Transitions | Speedup (`gittins` vs `exact_dp`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 4 (4,681, 585) | 4 KiB (13) | 0.43 [0.09] | 0.43 [0.11] | 1.11 [0.29] | 1.16 [0.24] | 14,146 | 2.68x |
| 4 (4,681, 585) | 8 KiB (28) | 0.37 [0.06] | 0.39 [0.08] | 1.00 [0.05] | 1.16 [0.10] | 23,374 | 2.98x |
| 4 (4,681, 585) | 16 KiB (56) | 0.35 [0.02] | 0.38 [0.01] | 0.99 [0.06] | 1.23 [0.15] | 39,444 | 3.20x |
| 4 (4,681, 585) | 32 KiB (113) | 0.51 [0.16] | 0.54 [0.18] | 1.52 [0.90] | 1.36 [0.87] | 68,425 | 2.52x |
| 4 (4,681, 585) | 64 KiB (227) | 0.34 [0.13] | 0.37 [0.07] | 1.46 [1.27] | 1.36 [1.04] | 116,389 | 3.69x |
| 4 (4,681, 585) | 128 KiB (454) | 0.44 [0.24] | 0.34 [0.18] | 5.73 [0.20] | 2.53 [0.52] | 172,648 | 7.51x |
| 5 (37,449, 4,681) | 4 KiB (13) | 1.48 [0.77] | 1.74 [0.72] | 7.22 [0.23] | 7.91 [0.85] | 113,818 | 4.54x |
| 5 (37,449, 4,681) | 8 KiB (28) | 1.84 [0.32] | 1.86 [0.20] | 6.71 [1.26] | 8.05 [1.84] | 189,862 | 4.32x |
| 5 (37,449, 4,681) | 16 KiB (56) | 1.44 [0.99] | 1.83 [0.84] | 6.26 [0.38] | 7.55 [0.30] | 326,780 | 4.13x |
| 5 (37,449, 4,681) | 32 KiB (113) | 1.14 [0.54] | 1.42 [0.95] | 6.52 [2.60] | 8.42 [1.78] | 592,600 | 5.94x |
| 5 (37,449, 4,681) | 64 KiB (227) | 1.53 [0.67] | 1.35 [0.91] | 7.52 [0.93] | 10.23 [1.80] | 1,112,485 | 7.55x |
| 5 (37,449, 4,681) | 128 KiB (454) | 1.68 [0.80] | 1.16 [0.81] | 10.94 [2.73] | 15.30 [9.03] | 2,104,633 | **13.18x** |

Notice that `compute_convex_hull` is budget-independent: a single ~0.35–0.51 ms
(depth 4) or ~1.14–1.84 ms (depth 5) pass computes numerical lower bounds and
breakpoint allocations for **every** budget $K \in \{0, \dots, |I|\}$ at once,
whereas `exact_dp` scales from 113k to 2.10M transitions at depth 5 and
`greedy_best` (`lookahead_allocate(h=1)`) pays per-step full-tree `selected_loss`
and DP-table overhead.

---

## 6. Caveats and Scope

- **Fixed candidate tree only:** All optimality claims hold strictly among
  prunings of a fixed candidate octree with fixed float32 corner values and fixed
  fitting samples. They do not optimize corner placement, guarantee out-of-sample
  test accuracy, ensure zero-set continuity, or preserve mesh topology.
- **Smooth interiors:** As shown in earlier repository studies, uniform grids
  still achieve lower volume MAE on smooth regions than octree fields at equal
  byte budgets.
- **Non-breakpoint budgets:** When a large condensed block $B_{m+1}$ straddles
  the exact split cap ($K_m < K < K_{m+1}$), `gittins_allocate` is guaranteed
  within $(K - K_m)\lambda_{m+1}$ of optimal and frequently matches exact DP via
  skip-and-pack + greedy remainder, but can still leave a non-zero integrality
  gap. The allocator exceeded DP loss on 23/255 depth-4 and 3/24 depth-5
  `wrong_sign` cases.
- **Descriptive timings:** Timing numbers are single-machine measurements on
  Windows x64 / MSVC 19.44 and reflect allocation time only (excluding candidate
  tree construction and fitting sample evaluation).

---

## 7. Reproduction

```powershell
cmake -S . -B build-rel -DSDF_WITH_CGAL=OFF "-DSDF_BOOST_HEADERS=<boost-include-dir>"
cmake --build build-rel --config Release --parallel 4
ctest --test-dir build-rel -C Release --output-on-failure

.\build-rel\Release\sdf_allocation_bounds_bench.exe --mode stress --out runs\allocation-bounds\stress
.\build-rel\Release\sdf_allocation_bounds_bench.exe --mode timing --out runs\allocation-bounds\timing --rounds 9
python scripts\allocation\allocation_bounds.py --exe build-rel\Release\sdf_allocation_bounds_bench.exe --stress-csv runs\allocation-bounds\stress\stress_cases.csv --timing-csv runs\allocation-bounds\timing\timing_raw.csv --out docs\allocation-bounds
python -m unittest discover -s tests -p "test_*.py"
```

Committed compact evidence under `docs/allocation-bounds/` (checksummed in
[SHA256SUMS.json](allocation-bounds/SHA256SUMS.json)):
- [v1_tree_diagnostics.csv](allocation-bounds/v1_tree_diagnostics.csv)
- [v1_budget_audit.csv](allocation-bounds/v1_budget_audit.csv)
- [stress_summary.csv](allocation-bounds/stress_summary.csv)
- [stress_failures.csv](allocation-bounds/stress_failures.csv)
- [timing_summary.csv](allocation-bounds/timing_summary.csv)
