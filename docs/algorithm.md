# Automated Strong-Coupling Expansion Algorithm

This document specifies the two-stage algorithm implemented in [`src/`](../src/README.md) to evaluate $`G_j^{(n)}(D; \{L_k\})`$ directly in $`\mathbb{Q}[D]`$ at arbitrary order $n$ and arbitrary spacetime dimension $D$. See [algebraic_formulation.md](algebraic_formulation.md) for the notation and definitions of $(e, A)$, $s(\Gamma)$, and $`\mathcal{I}_D(e, A)`$.

## 1. Computational Bottlenecks in Brute-Force Automation

A direct implementation of the algebraic rules faces two bottlenecks as order $n$ and dimension $D$ increase:

1. **Combinatorial and isomorphism explosion:** Enumerating upper-triangular adjacency matrices $A$ directly produces mostly disconnected candidates, and testing equivalence across all $V!$ vertex relabelings grows factorially with $`V \le n + 1`$.
2. **Curse of dimensionality in lattice sums:** Evaluating $`\mathcal{I}_D(e, A)`$ on a finite box $`[-n, n]^D`$ scales exponentially as $`(2n + 1)^D`$, fails to contract non-series-parallel reduced graphs with simple array operations, and yields only one integer dimension per run.

We resolve both bottlenecks with two dimension-independent stages.

## 2. Stage I: Canonical Vacuum-Graph Enumeration and Symmetry Numbers

Implemented in [`src/graph_enumeration.py`](../src/graph_enumeration.py). Setting $e = 0$ decouples internal topology from external-line placement, so we first generate all distinct unlabeled connected vacuum graphs $A$ with $`1 \le V \le n + 1`$ vertices and attach external lines afterward.

### 2.1 Off-Diagonal Connectivity Before Self-Loops

To avoid disconnected candidates, off-diagonal connectivity is constructed first and self-loops are placed afterward (`canonical_families_for_rank_shard`). Connectivity depends only on the off-diagonal line count $`N_{\mathrm{off}} = \sum_{u < v} A_{uv} \in [V - 1, n]`$, leaving $`N_{\mathrm{loop}} = n - N_{\mathrm{off}}`$ self-loops for the diagonal. The single-vertex case $V = 1$ is simply $A = ((n))$.

- **Trees ($`N_{\mathrm{off}} = V - 1`$):** Every connected graph is a spanning tree. Using Cayley's bijection, we iterate over all $`V^{V-2}`$ Prüfer sequences in $`\{0, \dots, V - 1\}^{V-2}`$ (`prufer_sequence_by_rank`) and reconstruct each tree in $`O(V \log V)`$ time with a min-heap, so every candidate is connected.
- **Graphs with cycles or parallel lines ($`N_{\mathrm{off}} \ge V`$):** For each underlying simple-graph edge count $`N_{\mathrm{edge}}`$ satisfying $`V - 1 \le N_{\mathrm{edge}} \le \min\bigl(N_{\mathrm{off}}, \binom{V}{2}\bigr)`$, we enumerate $`N_{\mathrm{edge}}`$-edge subsets of distinct vertex pairs (`combination_by_rank`), filter for connectivity first, and expand positive multiplicity compositions summing to $`N_{\mathrm{off}}`$ (`positive_composition_by_rank`) only on connected simple graphs.
- **Self-loops:** Nonnegative integer tuples summing to $`N_{\mathrm{loop}}`$ across the $V$ diagonal entries are filtered when $`N_{\mathrm{loop}} \ge 2`$ by keeping only the lexicographically minimal representative under the off-diagonal vertex automorphism group $`\mathrm{Aut}_v(A_{\mathrm{off}})`$.

### 2.2 Branch-and-Bound Canonicalization

To select a unique canonical matrix $`[A] = \min_{\sigma} A^\sigma`$ under lexicographic row comparison without scanning all $V!$ permutations, [`canonical_internal_adj`](../src/graph_enumeration.py) prunes suboptimal relabelings during depth-first search, where $`(A^\sigma)_{uv} = A_{\sigma(u)\sigma(v)}`$:

- **Initial upper bound:** Sorting vertices by the relabeling invariant $`\kappa(v) = (A_{vv}, \mathrm{sort}_\uparrow(A_{v,\ast}), \sum_u A_{vu})`$ provides a tight initial bound $`A_{\mathrm{best}}`$.
- **Prefix lower bound:** Given a partial permutation $`(\sigma(1), \dots, \sigma(t))`$ and unassigned vertex set $`\mathcal{M}`$, every completion satisfies $`A^\sigma \ge \underline{A}(\sigma_{1:t})`$, where row $`q \le t`$ of $`\underline{A}(\sigma_{1:t})`$ appends $`\mathrm{sort}_\uparrow\{A_{\sigma(q),w} : w \in \mathcal{M}\}`$ to $`(A_{\sigma(q)\sigma(1)}, \dots, A_{\sigma(q)\sigma(t)})`$ and rows $`q > t`$ are zero-padded. Any branch with $`\underline{A}(\sigma_{1:t}) \ge A_{\mathrm{best}}`$ is pruned immediately.

### 2.3 External-Line Orbits and Exact Symmetry Number

For each canonical vacuum graph $A$, we compute its vertex automorphism group $`\mathrm{Aut}_v(A) = \{\sigma : A^\sigma = A\}`$ by backtracking within equal-invariant vertex classes (`adjacency_automorphisms`). Nonnegative integer vectors $`e = (e_1, \dots, e_V)`$ summing to $j$ are deduplicated to unique orbit representatives $`\min_{\sigma \in \mathrm{Aut}_v(A)} (e_{\sigma(1)}, \dots, e_{\sigma(V)})`$ (`canonical_ext`).

By the orbit-stabilizer theorem applied to the $j!$ labelings of external source derivatives, the exact symmetry number (`rep_prefactor_and_degrees`) is

```math
s(\Gamma) = \frac{j!}{|\mathrm{Aut}_v(e, A)| \left(\prod_{v=1}^{V} e_v!\right) \left(\prod_{v=1}^{V} 2^{A_{vv}} A_{vv}!\right) \left(\prod_{1 \le u < v \le V} A_{uv}!\right)},
```

where $`\mathrm{Aut}_v(e, A) = \{\sigma \in \mathrm{Aut}_v(A) : e \circ \sigma = e\}`$, $`e_v!`$ and $`A_{uv}!`$ account for permutations of identical external and parallel internal lines, and $`2^{A_{vv}} A_{vv}!`$ accounts for self-loop reversals and permutations.

## 3. Stage II: Direct Symbolic-$`D`$ Lattice Contraction

Implemented in [`src/direct_symbolic_d.py`](../src/direct_symbolic_d.py) using exact univariate rational polynomials over $`\mathbb{Q}[D]`$ from [`src/qpoly.py`](../src/qpoly.py).

Expanding each $`\Delta_{\mathbf{r},\mathbf{r}'}`$ into its diagonal term $`-2D\,\delta_{\mathbf{r},\mathbf{r}'}`$ and nearest-neighbor unit steps $`\pm \hat{e}_\mu`$ shows that every lattice sum $`\mathcal{I}_D(e, A)`$ is an exact polynomial in $`\mathbb{Z}[D]`$ of degree at most $n$, with $`\mathcal{I}_0 = 0`$ for all $`n \ge 1`$. Two immediate reductions apply before graph contraction (`lattice_polynomial_for_shape`):

- **Pinned-set caching:** Because $`\delta_{\mathbf{0},\mathbf{r}_v}^{\,e_v} = \delta_{\mathbf{0},\mathbf{r}_v}`$ whenever $`e_v \ge 1`$, $`\mathcal{I}_D(e, A)`$ depends only on $A$ and the pinned-vertex set $`P = \{v : e_v > 0\}`$, so the polynomial is cached and reused across $`G_1, G_2, G_3`$.
- **Global self-loop factoring:** Diagonal entries factor out immediately as $`C_{\mathrm{global}}(D) = \prod_{v=1}^{V} (-2D)^{A_{vv}}`$.

### 3.1 Three-Term Symbolic Displacement Representation

Instead of storing a $D$-dimensional array on each edge, every translation-invariant two-point factor $`F_{u,v}`$ on an edge $(u, v)$ is encoded as a formal sum of displacement terms $`\tau = (c(D), \eta, \mathcal{E})`$ (`SymbolicOffsetTerm`), where $`c(D) \in \mathbb{Q}[D]`$, $`\eta = (\eta_1, \dots, \eta_k) \in \mathbb{Z}^k`$, and $`\mathcal{E} = \{h^{(1)}, \dots, h^{(N_{\mathrm{cons}})}\} \subset \mathbb{Z}^k`$, representing the $D$-dimensional kernel

```math
\mathcal{K}_\tau(\mathbf{r}_u, \mathbf{r}_v) = c(D) \sum_{\mu_1=1}^{D} \cdots \sum_{\mu_k=1}^{D} \delta_{\,\mathbf{r}_u + \sum_{\alpha=1}^{k} \eta_\alpha \hat{e}_{\mu_\alpha},\,\mathbf{r}_v} \prod_{q=1}^{N_{\mathrm{cons}}} \delta_{\,\mathbf{0},\,\sum_{\alpha=1}^{k} h_\alpha^{(q)} \hat{e}_{\mu_\alpha}}.
```

Reversing edge orientation maps $`\eta \mapsto -\eta`$. Because the $2D + 1$ Kronecker deltas in $`\Delta_{\mathbf{r}_u,\mathbf{r}_v}`$ have disjoint supports on $`\mathbb{Z}^D`$ and nearest-neighbor weights satisfy $`1^{A_{uv}} = 1`$, any bundle of $`A_{uv} \ge 1`$ parallel lines $`(\Delta_{\mathbf{r}_u,\mathbf{r}_v})^{A_{uv}}`$ initializes for all $D$ to three terms:

```math
F_{u,v} = \bigl((-2D)^{A_{uv}}, (), \emptyset\bigr) \oplus \bigl(1, (+1), \emptyset\bigr) \oplus \bigl(1, (-1), \emptyset\bigr).
```

### 3.2 Exact Elimination of Unpinned Vertices with One or Two Neighbors

To shrink each graph before evaluating cycles, we iteratively eliminate every unpinned vertex $`v \notin P`$ that has one or two remaining neighbors $`\mathcal{N}(v)`$ in the reduced graph, choosing at each step the vertex that minimizes the intermediate term count:

- **One remaining neighbor ($`\mathcal{N}(v) = \{w\}`$):** Summing $`\mathcal{K}_\tau`$ over $`\mathbf{r}_v \in \mathbb{Z}^D`$ drops the displacement delta and multiplies $`C_{\mathrm{global}}(D)`$ by $`\sum_{\tau \in F_{v,w}} c(D)\,\mathcal{P}(\dim\eta, \mathcal{E})`$, where $`\mathcal{P}`$ is defined in Section 3.3. For any single-line bridge ($`A_{vw} = 1`$), this evaluates immediately to $`(-2D) \cdot 1 + 1 \cdot D + 1 \cdot D = 0`$, terminating the graph in $O(1)$ operations and pruning $83\%$ to $92\%$ of all connected graphs at $n = 9$.
- **Two remaining neighbors ($`\mathcal{N}(v) = \{u, w\}`$):** Summing over $`\mathbf{r}_v \in \mathbb{Z}^D`$ convolves $`\tau_1 \in F_{u,v}`$ and $`\tau_2 \in F_{v,w}`$ by multiplying scalars and concatenating step vectors:

  ```math
  \tau_1 * \tau_2 = \Bigl(c_1 c_2,\; (\eta^{(1)}, \eta^{(2)}),\; (\mathcal{E}_1, 0_{k_2}) \cup (0_{k_1}, \mathcal{E}_2)\Bigr).
  ```

  If a factor $`F_{u,w}^{\mathrm{old}}`$ already joins $(u, w)$, the two parallel factors merge by enforcing equality of their net displacements:

  ```math
  \tau_{\mathrm{old}} \odot \tau_{\mathrm{new}} = \Bigl(c_{\mathrm{old}} c_{\mathrm{new}},\; (\eta^{\mathrm{old}}, 0_{k_{\mathrm{new}}}),\; \mathcal{E}_{\mathrm{pad}} \cup \bigl\{(\eta^{\mathrm{old}}, -\eta^{\mathrm{new}})\bigr\}\Bigr).
  ```

### 3.3 Set-Partition Axis Counting on the Reduced Graph

On the remaining reduced graph, every unpinned vertex has at least three neighbors, and every closed cycle or pair of pinned vertices imposes a linear zero-displacement constraint on the lattice steps. We sum over all combinations of one displacement term from each remaining edge factor, collecting $K$ total step variables. Assigning symbolic position $`\Phi(v) = 0 \in \mathbb{Z}^K`$ to all pinned vertices $`v \in P`$ and propagating $`\Phi(w) = \Phi(u) + \tilde{\eta}_{u,w}`$ across a spanning forest (where $`\tilde{\eta}_{u,w} \in \mathbb{Z}^K`$ embeds edge $(u, w)$ into the shared $K$-variable space), each cycle edge or second pinned vertex appends a closure row $`\Phi(u) + \tilde{\eta}_{u,w} - \Phi(w)`$. Together with any carried constraints $`\mathcal{E}`$, these rows form an integer constraint matrix $`M \in \mathbb{Z}^{N_{\mathrm{cons}} \times K}`$ imposing $`\sum_{\alpha=1}^{K} M_{q,\alpha} \hat{e}_{\mu_\alpha} = \mathbf{0}`$ for $`q = 1, \dots, N_{\mathrm{cons}}`$.

Grouping axis indices $`(\mu_1, \dots, \mu_K) \in \{1, \dots, D\}^K`$ by equal coordinate axes induces a set partition $`\pi = \{B_1, \dots, B_r\} \in \Pi_K`$ into $`r = |\pi|`$ blocks assigned to $r$ distinct axes. By linear independence of distinct lattice basis vectors, $\pi$ satisfies $M$ if and only if every block sum vanishes, and there are $`(D)_r`$ injective axis choices per valid partition (`partition_count_polynomial`):

```math
\mathcal{P}(K, M) = \sum_{\substack{\pi = \{B_1,\dots,B_r\} \in \Pi_K \\ \sum_{\alpha \in B_\ell} M_{q,\alpha} = 0\;\forall q,\ell}} D(D-1)\cdots(D - |\pi| + 1) \in \mathbb{Z}[D].
```

### 3.4 Worked Verification Check: 4-Cycle $`C_4`$ in $`G_1^{(4)}`$

For the 4-cycle $`C_4`$ with one pinned vertex $`v_4`$ and three unpinned vertices $`v_1, v_2, v_3`$ ($s = 1/2$, contributing to $`L_2^3 L_3`$), eliminating the two opposite unpinned degree-2 vertices $`v_1`$ and $`v_2`$ produces two effective two-step factors between $`v_3`$ and $`v_4`$:

```math
\bigl(4D^2, (), \emptyset\bigr) \oplus \bigoplus_{\epsilon_1 \in \{\pm 1\}} \bigl(-4D, (\epsilon_1), \emptyset\bigr) \oplus \bigoplus_{\epsilon_1,\epsilon_2 \in \{\pm 1\}} \bigl(1, (\epsilon_1, \epsilon_2), \emptyset\bigr).
```

Merging these two parallel factors appends $`\eta^{\mathrm{top}} - \eta^{\mathrm{bot}} = 0`$, and eliminating the remaining leaf $`v_3`$ via $`\mathcal{P}(K, M)`$ yields $`16D^4`$ at $K = 0$, $`48D^3`$ at $K = 2$, and at $K = 4$ six balanced constraints $M = (1, 1, -1, -1)$, each admitting one 1-block collinear partition $`\{\{1,2,3,4\}\}`$ and two 2-block orthogonal partitions $`\{\{1,3\},\{2,4\}\}`$ and $`\{\{1,4\},\{2,3\}\}`$:

```math
6\bigl[(D)_1 + 2(D)_2\bigr] = 6\bigl[D + 2D(D-1)\bigr] = 12D^2 - 6D.
```

Summing gives $`\mathcal{I}_D(C_4) = 16D^4 + 48D^3 + 12D^2 - 6D`$, and $`\frac{1}{2}\mathcal{I}_D(C_4)L_2^3 L_3 = (8D^4 + 24D^3 + 6D^2 - 3D)L_2^3 L_3`$.

## 4. Reference Graph Counts ($`n = 0 \dots 9`$)

Use these exact counts to verify any re-implementation: unlabeled vacuum graphs $F(n)$, surviving massless graphs, total connected graphs $`|\mathcal{G}_{j,n}|`$, and distinct $`L_k`$-product terms in $`G_j^{(n)}(D)`$.

| $n$ | $F(n)$ | $`G_1`$: Nonzero / Total (Terms) | $`G_2`$: Nonzero / Total (Terms) | $`G_3`$: Nonzero / Total (Terms) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 1 / 1 (1) | 1 / 1 (1) | 1 / 1 (1) |
| 1 | 2 | 1 / 2 (1) | 2 / 3 (2) | 2 / 3 (2) |
| 2 | 4 | 2 / 6 (2) | 5 / 10 (4) | 7 / 13 (4) |
| 3 | 11 | 5 / 20 (4) | 15 / 39 (7) | 26 / 59 (8) |
| 4 | 30 | 14 / 74 (8) | 49 / 161 (12) | 101 / 281 (14) |
| 5 | 95 | 43 / 289 (14) | 174 / 709 (21) | 415 / 1,388 (24) |
| 6 | 328 | 148 / 1,203 (24) | 668 / 3,267 (34) | 1,803 / 7,104 (41) |
| 7 | 1,211 | 540 / 5,221 (41) | 2,712 / 15,645 (55) | 8,093 / 37,227 (66) |
| 8 | 4,779 | 2,125 / 23,623 (66) | 11,632 / 77,388 (88) | 37,765 / 199,817 (105) |
| 9 | 19,902 | 8,836 / 110,655 (105) | 52,141 / 393,830 (137) | 181,982 / 1,094,881 (165) |

[Overview](../README.md) | [Algebraic Formulation](algebraic_formulation.md) | [Source Code Reference](../src/README.md) | [Distributed Execution](../slurm/README.md)
