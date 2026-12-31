# Antipodal-folded finite-difference two-server PIR with 4 KiB records

> Written against `rules.md` revision 6.4, sections 2 to 8. For any odd degree `D ≥ 5` with `m = 2D − 1` variables,
> every complementary pair `{y, ~y} ⊂ {0, 1}^m` satisfies `|y| + |~y| = 2D − 1`, so **exactly one** of `y` and `~y`
> has Hamming weight at least `D` while the homogeneous degree-`D` polynomial vanishes identically on the other.
> Folding each antipodal pair `{y, ~y}` into slot `fold(y) = y[0..m−2] ⊕ (y_{m−1}·1^{m−1}) ∈ {0, 1}^{m−1}` cuts
> per-server storage in half to `S = w·2^{m−1}` with **zero unused blocks**, **zero extra preprocessing gates**
> (`G_P = w·Z(m, D)`), and a **2(m − 1)-gate linear server answer circuit** (`G_A = 64` at `m = 33, D = 17`),
> while all `V(m, r)` folded read addresses remain strictly pairwise distinct (`|E_1 ⊕ E_2| ≤ 2r = D − 1 < m`).
> At `n = 10^14` within the `S ≤ 4n` storage budget, the nominated direct sum `2·m33D17 + 10·m29D15` achieves
> **`W = 1,996,228,264,624`** (`S = 3.6944n ≤ 4n`), improving the `W`-within-`4n` objective by **25.05×** over
> Half-DB (`50.00T`). Every cost below is exact for the explicit circuits described; `costs.py` evaluates the cost
> theorem (§5) and lists the 10 native points and 5 Pareto-optimal direct sums (§6).

Notation. `w = 32768 = 2^{15}` (one block). `C(a, b)` is a binomial coefficient, zero when `b < 0` or `b > a`.
`V(m, r) = Σ_{s=0..r} C(m, s)`. `[m] = {0, …, m − 1}`. For `U ⊆ [m]`, `1_U ∈ {0, 1}^m` is its indicator vector,
`supp(y) = {p ∈ [m] : y_p = 1}`, `|y| = |supp(y)|`, `~y = y ⊕ 1^m`, and `int(u) = Σ_{p=0}^{m−2} u_p 2^p`.
All bit arithmetic is over F₂; `⊕` is XOR.

## 0. The theorem

**Theorem.** Let `D ≥ 5` be an odd integer, and put `m = 2D − 1`, `r = (D − 1) / 2 ≥ 2` (so `m = 4r + 1 ≥ 9`),
`D' = D − 1 = 2r ≥ 4`, and `B = V(m, r)`. There is a two-server PIR scheme for databases of
`n0 = w·C(m, D) = w·C(m, D')` bits, with perfect correctness and perfect one-server privacy, whose circuits
have, for each server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `w·2^{m − 1}` |
| `R_j` (read nodes) | `V(m, r)` |
| `B_j` (distinct blocks read) | `V(m, r)` |
| `U_j` (distinct stored bits used) | `w·V(m, r)` |
| `G_A,j` (answer gates) | `2·(m − 1)` |
| `G_P,j` (preprocessing gates) | `w·Z(m, D)` |
| `C_q,j`, `C_a,j` (message lengths) | `m`, `w·V(m, r)` |

and, for the client,

    G_Q = Q(m, D),
    G_R = G_beta(m, D) + w·(4·V(m, r) − 1) + 3·(w − 1),

where

    Z(m, D)      = Σ_{p=0}^{m−1} Σ_{t=1}^{min(D, m−p)} C(m − p − 1, t − 1)·(2^p − V(p, D − t)),
    G_beta(m, D) = 2·(14·r^2 + 4·r) + 2·m + Σ_{s=2}^{r} C(m, s)·(3s − 1) + Σ_{s=1}^{r} C(m, s)·(4s + 2),

and `Q(m, D)` is the exact gate count of the query circuit `build_query(m, D)` of §4.3 (complement unranking
`build_unrank(m, D − 1)` plus `m` XNOR/XOR gates, computed exactly by `costs.py`). Hence the native scored costs are

    W = w·V(m, r) + 2·(m − 1),      S = w·2^{m − 1},      C = m + w·V(m, r),
    L = Q(m, D) + G_beta(m, D) + w·(4·V(m, r) − 1) + 3·(w − 1),
    P = w·2^{m − 1} + w·Z(m, D),

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

**Index and complement subset.** The index `i ∈ [n0]` arrives as `⌈log₂ n0⌉` binary wires. Because `w = 2^{15}`,
its low 15 bits are the copy number `c = i mod w`, and its remaining `b = ⌈log₂ C(m, D')⌉` bits are the rank
`s = ⌊i / w⌋ ∈ [C(m, D')]` (both pure wiring). Let `S' ⊆ [m]` be the `s`-th `D'`-subset in colex order, and set
its complement `S = [m] \ S'`. Because `m = 2D − 1` and `D' = D − 1`, the map `S' ↦ [m] \ S'` is a bijection
between `D'`-subsets and `D`-subsets of `[m]`, with indicator `1_S = ~1_{S'}`.

**Polynomials.** Write the database as `w` copies. Copy `c ∈ [w]` has one coefficient `a^c_T = x_{w·rank([m] \ T) + c}`
for each `D`-subset `T ⊆ [m]`, defining the homogeneous degree-`D` multilinear polynomial

    f_c(y) = ⊕_{|T| = D} a^c_T · Π_{p ∈ T} y_p,    y ∈ {0, 1}^m.

Clearly `f_c(y) = 0` identically whenever `|y| < D`.

**Antipodal folding and stored structure (both servers identical).** Define the linear folding map
`fold : {0, 1}^m → {0, 1}^{m − 1}` by

    fold(y)_p = y_p ⊕ y_{m − 1}    for p ∈ {0, …, m − 2}.

Its kernel is `{0^m, 1^m}`, so each `u ∈ {0, 1}^{m − 1}` has exact preimage `{u‖0, (~u)‖1}`. Since
`|u‖0| + |(~u)‖1| = m = 2D − 1`, **exactly one** of `u‖0` and `(~u)‖1` has Hamming weight `≥ D`; denote this unique
high-weight representative by `y_hi(u)`. Thus `u ↦ y_hi(u)` is a bijection from `{0, 1}^{m − 1}` onto
`{y ∈ {0, 1}^m : |y| ≥ D}`, and for every `y ∈ {0, 1}^m` and every copy `c ∈ [w]`,

    f_c(y) = 1[|y| ≥ D] · f_c(y_hi(fold(y))).                                              (★)

On each server, block `int(u)` (`0 ≤ int(u) < 2^{m − 1}`) stores the `w`-bit record
`T[u] = (f_0(y_hi(u)), …, f_{w − 1}(y_hi(u)))`, with bit `c` holding `f_c(y_hi(u))`. Total storage is
`S_j = w·2^{m − 1}` bits (`2^{m − 1}` contiguous 4 KiB blocks, zero alignment gaps and zero unused blocks).

**Query.** From rank `s`, the client computes `v' = 1_{S'} ∈ {0, 1}^m` (`|S'| = D − 1`), draws `z` uniformly from
`{0, 1}^m` (`m` uniform coins), sets `q_1 = z` (wiring), and computes `q_{2, p} = z_p ⊕ (1 − v'_p) = XNOR(z_p, v'_p)`
for each `p ∈ [m]`, so `q_2 = z ⊕ 1_S`. The client sends `q_1` to server 1, sends `q_2` to server 2, and retains
`(q_1, v', q_2, c)` in its state (zero extra gates).

**Answer.** Server `j` receives `q_j ∈ {0, 1}^m`. For every subset `E ⊆ [m]` with `|E| ≤ r`, in canonical order
(by increasing size `s = 0, …, r`, then lexicographically), it reads block `int(fold(q_j ⊕ 1_E))` and forwards the
`w`-bit block `a_{j, E} = T[fold(q_j ⊕ 1_E)]`. The answer is these `B = V(m, r)` blocks in order (`w·V(m, r)` bits).

**Reconstruction.** From `(q_1, v', q_2)`, the client computes binary scalar coefficients

    β_j(E) = 1[E ⊆ S] ∧ 1[|q_j ⊕ 1_E| ≥ D]    for j ∈ {1, 2}, E ⊆ [m], |E| ≤ r,

accumulates bitwise over all `w` record positions

    acc = ⊕_{|E| ≤ r} ( (β_1(E) ∧ a_{1, E}) ⊕ (β_2(E) ∧ a_{2, E}) ),

and outputs bit `c` of `acc` via the reference multiplexer tree `M(w, 1)`.

## 2. Correctness

Fix any database `x`, any index `i` (so `c`, `S'`, and `S = [m] \ S'` with `|S| = D`), and any coins `z ∈ {0, 1}^m`.
Drop the copy index `c` and write `f = f_c`.

**Lemma 1 (Finite-difference identity).** `⊕_{U ⊆ S} f(z ⊕ 1_U) = a_S`.

*Proof.* By linearity over F₂ it suffices to check a single monomial `g_T(y) = Π_{p ∈ T} y_p` with `|T| = D`. If
some `p ∈ S \ T`, pairing `U` with `U △ {p}` cancels all terms. Otherwise `S ⊆ T`, hence `T = S` (since
`|S| = |T| = D`), and the sum factors as `Π_{p ∈ S} ((z_p ⊕ 0) ⊕ (z_p ⊕ 1)) = 1`. ∎

**Lemma 2 (Half-ball split and antipodal folding).** With `q_1 = z`, `q_2 = z ⊕ 1_S`, and `r = (D − 1)/2`,

    ⊕_{|E| ≤ r} ( (β_1(E) ∧ T[fold(q_1 ⊕ 1_E)]) ⊕ (β_2(E) ∧ T[fold(q_2 ⊕ 1_E)]) ) = a_S.

*Proof.* Because `|S| = D = 2r + 1` is odd, every subset `U ⊆ S` has either `|U| ≤ r` or `|S \ U| ≤ r`, and never
both. Setting `E = U` when `|U| ≤ r` gives `z ⊕ 1_U = q_1 ⊕ 1_E`; setting `E = S \ U` when `|U| ≥ r + 1` gives
`z ⊕ 1_U = (z ⊕ 1_S) ⊕ 1_{S \ U} = q_2 ⊕ 1_E`. Therefore Lemma 1 becomes
`a_S = ⊕_{E ⊆ S, |E| ≤ r} (f(q_1 ⊕ 1_E) ⊕ f(q_2 ⊕ 1_E))`. Applying the exact antipodal identity `(★)`,
`f(q_j ⊕ 1_E) = 1[|q_j ⊕ 1_E| ≥ D] · T[fold(q_j ⊕ 1_E)]`, and multiplying by `1[E ⊆ S]` yields
`β_j(E) ∧ T[fold(q_j ⊕ 1_E)] = 1[E ⊆ S] · f(q_j ⊕ 1_E)` for all `|E| ≤ r`. Summing over `|E| ≤ r` gives `a_S`. ∎

**Lemma 3 (Weight-threshold identity for `β_j(E)`).** For any `E ⊆ [m]` of size `s = |E| ≤ r`, let
`k = |E ∩ supp(q_1)| ∈ {0, …, s}`. Whenever `E ⊆ S`:

1. `|q_1 ⊕ 1_E| ≥ D  ⟺  |q_1| ≥ D − s + 2k`,
2. `|q_2 ⊕ 1_E| ≥ D  ⟺  |q_2| ≥ D + s − 2k`,
3. both thresholds `D − s + 2k` and `D + s − 2k` lie in `[D − r, D + r] = [r + 1, 3r + 1] ⊆ [2, m − 1]`.

*Proof.* Flipping `E` turns the `k` ones of `q_1` inside `E` into zeros and the `s − k` zeros into ones, so
`|q_1 ⊕ 1_E| = |q_1| + (s − k) − k = |q_1| + s − 2k`, proving (1). Whenever `E ⊆ S`, `q_{2, p} = 1 − q_{1, p}` for
every `p ∈ E`, so `|E ∩ supp(q_2)| = s − k` and `|q_2 ⊕ 1_E| = |q_2| + k − (s − k) = |q_2| − s + 2k`, proving (2).
Since `0 ≤ k ≤ s ≤ r`, `s − 2k ∈ [−r, r]`, so both thresholds lie in `[D − r, D + r] = [r + 1, 3r + 1]`. Since
`r ≥ 2` and `m = 4r + 1`, `r + 1 ≥ 3 ≥ 2` and `3r + 1 = m − r ≤ m − 2 < m`, proving (3). ∎

Correctness holds for every database, index, and coin string (`ε_c = 0`, perfect).

## 3. Privacy

Server 1 receives `q_1 = z`, which is uniform on `{0, 1}^m` independent of `i`. Server 2 receives `q_2 = z ⊕ 1_S`;
for every fixed `S`, `z ↦ z ⊕ 1_S` is a bijection on `{0, 1}^m`, so `q_2` is also uniform on `{0, 1}^m` independent
of `i`. Thus statistical distance is `0` for every pair of indices (`ε_p = 0`, perfect).

## 4. Circuits and exact gate counts

### 4.1 Preprocessing: `G_P,j = w·Z(m, D)`

Each copy `c ∈ [w]` is preprocessed independently by the sparse `m`-layer subset zeta transform over `{0, 1}^m`:
initialize `state[y] = a^c_T` for `y = 1_T` (`|T| = D`) and `state[y] = 0` for all `|y| ≠ D`. For `p = 0, …, m − 1`,
in-place update `state[y] ← state[y] ⊕ state[y ⊕ e_p]` for every `y ∈ {0, 1}^m` with `y_p = 1`. Omitting operations
where either operand is identically `0` (constant `0 ⊕ v = v` is wiring):

- Before layer `p`, `state[y]` is nonzero iff the high prefix `y_{p..m−1}` has weight `t ≤ D` and total weight
  `|y| ≥ D` (i.e., `|y_{0..p−1}| ≥ D − t`).
- At layer `p`, an XOR gate is emitted at `y` iff `y_p = 1` AND both `state[y]` and `state[y ⊕ e_p]` are nonzero.
  Writing `t = |y_{p..m−1}| ∈ {1, …, min(D, m − p)}`, there are `C(m − p − 1, t − 1)` choices for `y_{p+1..m−1}`,
  and `state[y ⊕ e_p]` is nonzero iff `|y_{0..p−1}| ≥ D − (t − 1) = D − t + 1` (which automatically implies
  `|y_{0..p−1}| ≥ D − t` for `state[y]`), giving `2^p − V(p, D − t)` choices for `y_{0..p−1}`.

Every XOR gate is emitted at a state with `|y| ≥ D + 1 > D`, and after layer `m − 1`, for every `u ∈ {0, 1}^{m − 1}`
we wire `T[u]_c = state[y_hi(u)]` (every output satisfies `|y_hi(u)| ≥ D`, and no `state[y]` with `|y| < D` is ever
computed or stored). Across all `w` independent copies, the exact preprocessing gate count is

    G_P,j = w · Z(m, D) = w · Σ_{p=0}^{m−1} Σ_{t=1}^{min(D, m−p)} C(m − p − 1, t − 1)·(2^p − V(p, D − t)).

### 4.2 Answer: `G_A,j = 2·(m − 1)`, `R_j = B_j = V(m, r)`, `U_j = w·V(m, r)`

Because `fold : {0, 1}^m → {0, 1}^{m − 1}` is F₂-linear, for every `E ⊆ [m]`,

    fold(q_j ⊕ 1_E) = fold(q_j) ⊕ fold(1_E).

Given `q = q_j ∈ {0, 1}^m`, the answer circuit:
1. Computes `u_{0, p} = q_p ⊕ q_{m − 1}` for `p = 0, …, m − 2` (`m − 1` XOR gates).
2. Computes `¬u_{0, p}` for `p = 0, …, m − 2` (`m − 1` NOT gates).
3. For each `E ⊆ [m]` with `|E| ≤ r` in canonical order, forms the `(m − 1)`-bit read address `addr(E)` with zero
   gates by wiring bit `p ∈ {0, …, m − 2}` to `u_{0, p}` if `fold(1_E)_p = 0` and to `¬u_{0, p}` if `fold(1_E)_p = 1`,
   issues a read node at address `addr(E)` (constant base `0`), and forwards all `w` bits to the output.

**Exact gate count (`G_A,j = 2·(m − 1)`):** Every `u_{0, p}` feeds `addr(∅)` directly, and because `r ≥ 2 ≥ 1`,
every singleton `E = {p}` (`p ∈ {0, …, m − 2}`) has `|E| = 1 ≤ r` and `fold(1_{{p}}) = e_p`, so every NOT gate
`¬u_{0, p}` directly feeds bit `p` of read address `addr({p})` (and NOT gates feeding read addresses cannot be
absorbed into a two-input gate, `rules.md` §5 kind 3). No two XOR gates share an input pair, so exact `G_A,j = 2·(m − 1)`.

**Pairwise distinctness (`B_j = R_j = V(m, r)`, `U_j = w·V(m, r)`):** For any `E_1, E_2 ⊆ [m]` with
`|E_1|, |E_2| ≤ r`, `fold(q ⊕ 1_{E_1}) = fold(q ⊕ 1_{E_2}) ⟺ fold(1_{E_1 △ E_2}) = 0 ⟺ E_1 △ E_2 ∈ {∅, [m]}`.
Since `|E_1 △ E_2| ≤ |E_1| + |E_2| ≤ 2r = D − 1 < 2D − 1 = m`, we cannot have `E_1 △ E_2 = [m]`, so
`addr(E_1) = addr(E_2) ⟺ E_1 = E_2`. Thus all `V(m, r)` read addresses are strictly pairwise distinct on every
execution (`B_j = R_j = V(m, r)`), and every bit of every read block feeds the output (`U_j = w·V(m, r)`).
Furthermore, every stored block `u ∈ {0, 1}^{m − 1}` is read and output on execution `q = u‖0` (`E = ∅`), so zero
stored bits are unused.

### 4.3 Query: `G_Q = Q(m, D)` (procedure-defined, `build_query(m, D)`)

The query circuit `build_query(m, D)` takes the rank `s` (`b = ⌈log₂ C(m, D')⌉` wires, where `D' = D − 1`) and
coins `z` (`m` wires), computes `v' = 1_{S'} = build_unrank(c, s, m, D')` (with `|S'| = D'`), and computes
`q_{2, p} = z_p ⊕ (1 − v'_p)` (`m` two-input gates: `XNOR(z_p, v'_p)`, or `XOR(z_p, u)` if `v'_p = NOT(u)` so any
output negation is absorbed with zero standalone NOT gates).

**Uniform structural colex unranking `build_unrank(c, s, m, D')` (for all `m, D'` with `D' ≥ 1`, `m − D' ≥ 5`).**
In our scheme `m = 2D − 1` and `D' = D − 1`, so `m − D' = D ≥ 5 > 4`. Keep physical state flags `τ_1, …, τ_{D'}`
only for the non-zero remaining counts `t ∈ {1, …, D'}` (initially `τ_{D'} = 1`; the absorbing done state `t = 0`
emits no gate and is tracked only at compile time) and a residual bus `s` on `b = ⌈log₂ C(m, D')⌉` wires.
All internal wires are tracked as signed literals `(wire, polarity)` so every internal negation is absorbed into
the 4-bit truth table of its consuming two-input gate. At compile time the builder maintains, for each reachable
*true* remaining count `t* ∈ {0, 1, …, D'}`:
- a union `I_{t*}` of closed integer intervals (merged via `merge_iv_c`, collapsing to the enclosing hull
  `[(res[0][0], res[-1][1])]` whenever `len(res) > IV_CAP = 8`, i.e., at least nine disjoint merged intervals;
  block splits via `split_blocks_c` over `width`-bit blocks collapse soundly to the enclosing block hull
  `[(k << width, ((ke + 1) << width) - 1)]` whenever the first and last block indices `k = a >> width`,
  `ke = b >> width` satisfy `ke − k > BLOCK_CAP = 4`, i.e., at least six blocks),
- a set `P_{t*}` of bit indices `j` where a Rule-4b shift `+2^j` may currently be pending, and
- an optional flag `msb_only[t*] = (w_{t*} − 1, C(p, t*))` recording when `t*` was entered solely via a 1-step
  Rule-4b shift that placed `[r* ≥ C(p, t*)]` directly on wire `s_{w_{t*} − 1}`.

At each step `p = m − 1` down to `0`, the builder executes five uniform structural rules:
- **Per-step bus trim.** Truncate `s` to `b_p = ⌈log₂ max_{t ∈ T} C(p + 1, t)⌉` wires (`0` if the maximum is `1`),
  and replace each `I_{t*}` (`t* ∈ {0} ∪ T`) by `I_{t*} mod 2^{b_p}`.
- **Per-state comparison and Rule 3 (cap-prefix carry folding).** For each active `t ∈ T` (`t ≥ 1`):
  - If `C(p, t) = 0` (`p < t`), set `ι_t = τ_t`.
  - If `C(p, t) ≥ C(p + 1, t)`, element `p` is never taken at state `t`.
  - Otherwise let `w_t = min(b_p, ⌈log₂ C(p + 1, t)⌉)` and `r_t = ⌈log₂ C(p, t − 1)⌉` (`0` if `C(p, t − 1) ≤ 1`),
    and form the ripple carry chain of `s[:w_t] + (2^{w_t + 1} − C(p, t))`: `c_0 = 0`, `c_{j+1} = s_j ∨ c_j` if
    `k_j = 1` else `s_j ∧ c_j`, where `k_j` is bit `j` of `2^{w_t + 1} − C(p, t)`.
    - *Rule 3 (cap-prefix carry folding):* For `j ≥ r_t`, `c_{j+1}` feeds only `c_{w_t}`. If
      `msb_only[t] = (w_t − 1, C(p, t))`, omit all carry gates for `j ≥ r_t` and set `c_{w_t} = s_{w_t − 1}`.
      Otherwise, whenever `j ≥ r_t`, `P_t = ∅` (no pending Rule-4b shift), `k_j = 1`, bit `j` of `C(p, t)` is `0`,
      and `(C(p, t) & ¬(2^{j+1} − 1)) | 2^j ≥ C(p + 1, t)`, omit the OR gate (`c_{j+1} = c_j`) and set bit `j` in
      `M_skip`.
- **Rule 5 (sound guard omission).**
  - *State-guard omission:* Set `ι_t = c_{w_t}` (omitting `τ_t`) iff for every other reachable true state
    `t' ∈ dom(I) \ {t}` (explicitly including `t' = 0` whenever `0 ∈ dom(I)`), either:
    (a) `max_{x ∈ I_{t'} mod 2^{w_t}} (x & ¬M_skip) < C(p, t)` (or `max(I_{t'} mod 2^{w_t}) < 2^{w_t − 1}` when
        `msb_only[t]` holds), or
    (b) `t = 1`, `t' ≥ 1`, and either `C(p, t') = 0` or (`C(p, t') ≤ C(p, 1)` and `w_{t'} ≥ w_1`).
    Otherwise set `ι_t = τ_t ∧ c_{w_t}`.
  - *Membership and state update:* Set `v'_p = ∨_{t ∈ T} ι_t` (with `allow_neg_out = False` on the final OR).
    Update each `t ∈ {1, …, D'}` reachable at `p − 1` by `τ'_t = (τ_t ∧ ¬ι_t) ∨ ι_{t+1}` (no `τ_0` wire is built;
    because `m − D' = D ≥ 5`, state `0` is entered at `p = m − D' ≥ 5`, so no `p ≤ 4` stay-folding exception
    ever applies).
- **Rules 1, 2, and 4 (carry-delta residual update).** Truncate `s` to `b_{p−1} = ⌈log₂ max_{t ∈ T'} C(p, t)⌉`.
  - *Rule 1 (skip `t = 1`):* State `t = 1` transitions to `t* = 0`, which never reads `s` again; emit zero
    residual-update gates for `t = 1`.
  - *Rule 2 (no high-bit clearing):* For each `t ≥ 2` with a comparison above, update only bits
    `j < min(b_{p−1}, w_t, r_t)`.
  - *Rule 4 (multi-step carry-delta / MSB observability folding):* Normally bit `j < r_t` updates as
    `s_j ← s_j ⊕ (ι_t ∧ (c_j ⊕ k_j))` (one gate for `ι_t ∧ ¬c_j` when `k_j = 1`). Rule 4b is eligible at
    `(p, t, j)` only when every pending shift `j_1 ∈ P_t` satisfies either `(j_1 ≥ r_t ∧ j < j_1)` (the old shift
    `j_1` is strictly above bit `j` and dropped by the `r_t`-bit window at the end of step `p`) or
    `(j_1 = j ∧ k_j = 1)` (same bit `j` with `flip_j = 0`, preserving the single `+2^j` shift without stacking).
    When eligible, `c_j ≠ 0`, and `low = C(p, t) mod 2^j > 0`, let `s_min = (C(p, t) & ¬(2^j − 1)) + 2^j`.
    (Note `j < r_t ⇒ 2^j < C(p, t − 1)`, so `s_min < C(p + 1, t)` always; and for any `j ≤ r_t − 2`,
    `s_min + 2^j < C(p, t) + 2^{j+1} ≤ C(p, t) + 2^{r_t − 1} < C(p, t) + C(p, t − 1) = C(p + 1, t)`, so ONLY
    `j = r_t − 1` can satisfy `s_min + 2^j ≥ C(p + 1, t)` — which together with the eligibility guard structurally
    enforces `|P_t| ≤ 1` for all `(m, D')`.) When `s_min + 2^j ≥ C(p + 1, t)`, `c_j = 0` occurs on
    `[C(p, t), C(p + 1, t))` only on the single block `[s_min, min(C(p + 1, t) − 1, s_min + low − 1)]`, whose true
    residual `y = s − C(p, t)` lies in `[y_min, y_max]` with `y_min = s_min − C(p, t)` and
    `y_max = min(C(p + 1, t) − 1, s_min + low − 1) − C(p, t)`. Require `y_max < 2^j` and test the forced-take chain
    `(p − k, t − k)` for `k = 1, 2, …` (updating `y_min ← y_min − C(p − k, t − k)`, `y_max ← y_max − C(p − k, t − k)`
    after each step): if at every step `y_min ≥ C(p − k, t − k)` and `y_max < 2^j` until `t − k = 1` or
    `⌈log₂ C(p − k, t − k − 1)⌉ ≤ j` (bit `j` dropped), replace `ι_t ∧ (c_j ⊕ k_j)` with `ι_t` when `k_j = 0`
    (`s_j ← s_j ⊕ ι_t`, 1 gate) and with `0` when `k_j = 1` (0 gates).

**Whole-range simulation invariant and proof of correctness for all odd `D ≥ 5` (`m = 2D − 1`, `D' = D − 1`).**
For any valid rank `s_0 ∈ [0, C(m, D'))`, let `S' ⊆ [m]` be the `s_0`-th `D'`-subset in colex order, and at the
start of step `p` let `(t*, r*)` be the exact mathematical greedy state: `t* = |S' ∩ {0, …, p}| ∈ {0, …, D'}` and
`r* = Σ_{u=1..t*} C(c_u, u) ∈ [0, C(p + 1, t*))`. Let `s_bus = int(s[:b_p])` be the integer on the physical bus.
We prove by downward induction on `p = m − 1, …, 0` that every valid input satisfies:
- **(I1 — State flags):** For every `t ∈ T` (`t ∈ {1, …, D'}`), `τ_t = [t* = t]` strictly (exact one-hot on all
  non-zero remaining counts, and `τ_t = 0` for all `t ∈ T` when `t* = 0`).
- **(I2 — Residual and pending shift):** If `t* ≥ 1`, then `s_bus mod 2^{w_{t*}} = r* + δ`, where either `δ = 0`,
  or `δ = 2^j` with `j ∈ P_{t*}`, `j < w_{t*}`, and `(p, t*, r*, j)` satisfies the forced-take chain contract
  (`C(p − k, t* − k) ≤ r*_k < 2^j` until `t* − k = 1` or `r_{t* − k} ≤ j`). Moreover, if
  `msb_only[t*] = (w_{t*} − 1, C(p, t*))`, then `s_{w_{t*} − 1} = [r* ≥ C(p, t*)]`.
- **(I3 — Sound true-state bus inclusion):** `t* ∈ dom(I)` and `s_bus ∈ I_{t*}` (indexed by the *true* state `t*`).

*Proof of induction.*
- *Base (`p = m − 1`):* `t* = D'`, `r* = s_0 ∈ [0, C(m, D'))`, `τ_{D'} = 1`, `s_bus = s_0 ∈ I_{D'} = {[0, C(m, D') − 1]}`,
  `δ = 0`, `P_{D'} = ∅`. Thus (I1)–(I3) hold.
- *Step `p` comparisons:* If `t* ≥ 1`, `c_{w_{t*}} = [r* ≥ C(p, t*)]`: when `msb_only[t*]` holds this is (I2);
  when `δ = 0`, `r* < C(p + 1, t*)` so every Rule-3 skipped bit `j ≥ r_{t*}` has `r*_j = 0` on the boundary prefix
  above `j`, leaving `c_{w_{t*}}` exact; when `δ = 2^j` (`P_{t*} ≠ ∅`), Rule 3 is disabled (`M_skip = 0`) and (I2)
  guarantees `C(p, t*) ≤ r* < 2^j`, so `s_lo = r* + 2^j ≥ r* ≥ C(p, t*)` (giving `c_{w_{t*}} = 1`) and agrees with
  `r*` on all bits `< j` (giving identical carries `c_0, …, c_{j−1}` and identical low-`j` difference bits).
- *Step `p` guard omission:* For every active `t ≠ t*`, (I3) ensures `s_bus ∈ I_{t*}`. Under clause (a),
  `s_bus mod 2^{w_t} ∈ I_{t*} mod 2^{w_t}` has masked value `< C(p, t)` (or `< 2^{w_t − 1}` under `msb_only[t]`),
  forcing `c_{w_t} = 0` and hence `ι_t = 0 = τ_t ∧ c_{w_t}`. Under clause (b) (`t = 1`, `t* ≥ 1`), whenever
  `c_{w_1} = 1` we have `s_bus mod 2^{w_{t*}} ≥ s_bus mod 2^{w_1} ≥ C(p, 1) ≥ C(p, t*)`, so `ι_{t*} = 1` already
  sets `v'_p = 1`; `t = 1` does not modify `s` (Rule 1), no `τ_0` wire exists, and `stay_1 = τ_1 ∧ ¬ι_1` is still `0`
  whenever `τ_1 = 0` (i.e., whenever `t* ≠ 1`, by (I1)). Thus `v'_p = [t* ≥ 1 ∧ r* ≥ C(p, t*)] = [p ∈ S']`, and for
  every `t ≥ 2`, `ι_t = [t* = t ∧ r* ≥ C(p, t)]` is exact.
- *Preservation to `p − 1`:*
  - *(I1):* For every `t ≥ 2`, `ι_t = [t* = t ∧ r* ≥ C(p, t)]` is exact, so `τ'_t = (τ_t ∧ ¬ι_t) ∨ ι_{t+1} = [t*' = t]`.
    For `t = 1`, by (I1) `τ_1 = [t* = 1]`: when `t* = 1`, `ι_1 = [r* ≥ C(p, 1)]` so `τ_1 ∧ ¬ι_1 = [t* = 1 ∧ r* < C(p, 1)]`;
    when `t* ≠ 1`, `τ_1 = 0` so `τ_1 ∧ ¬ι_1 = 0` regardless of clause (b). Combined with exact `ι_2`, this yields
    `τ'_1 = [t*' = 1]` strictly.
  - *(I2) and forced-take chain preservation:* Only `ι_{t*}` (when `t* ≥ 2`) can fire among `t ≥ 2`, so `s` is
    unchanged on `t* ≤ 1` or on non-takes (`r* < C(p, t*)`, which by (I2) forces `δ = 0`). When `t* ≥ 2` takes `p`,
    bits `j < r_{t*}` receive `((r* + δ) − C(p, t*)) mod 2^{r_{t*}}` plus `+2^j` if Rule 4b folds bit `j` on `c_j = 0`.
    Whenever Rule 4b fires at `(p, t*, j)`, the eligibility guard guarantees `|P_{t*}| ≤ 1` and either `P_{t*} = ∅`
    or the prior shift `j_1` either drops (`j_1 ≥ r_{t*} ∧ j < j_1`) or shares `j_1 = j` with `k_j = 1` (no stacking).
    On the single block `[s_min, min(C(p + 1, t*) − 1, s_min + low − 1)]` where `c_j = 0`, `_check_multistep_r4b`
    explicitly verifies `C(p − k, t* − k) ≤ lo_k ≤ hi_k < 2^j` at every step until `t* − k = 1` or `r_{t* − k} ≤ j`,
    preserving every downstream comparison `[y_k + 2^j ≥ C(p − k, t* − k)] = 1` and all bits `< j` until bit `j` is
    dropped. Any shift bit `≥ r_{t*}` is dropped by the `r_{t*}`-bit window; any shift bit `< r_{t*}` is recorded in
    `P'_{t* − 1}`; and if `t*' = t* − 1` is entered solely via `j = r_{t*} − 1` with `P_{t*} = ∅` and
    `s_min − C(p, t*) = C(p − 1, t*')`, then `s'_{r_{t*} − 1} = [r*' ≥ C(p − 1, t*')]`, establishing `msb_only[t*']`.
  - *(I3) and pre-hull soundness of `_sub_top` / `_shift_blk`:* Each true transition into `t*'` is soundly mapped into
    `I'_{t*'}`: `t* = 0` stays or receives `t* = 1` taking `p` (`s_bus mod 2^{w_1} = p`); `t* = t` staying has `δ = 0`
    and `s_bus mod 2^{w_t} < C(p, t)`; `t* = t + 1` taking `p` has `s_bus mod 2^{w_{t+1}} ∈ [C(p, t + 1), hi_cap]`
    (where `hi_cap = C(p + 1, t + 1) − 1` when `P_{t+1} = ∅`, and `2^{w_{t+1}} − 1` when `P_{t+1} ≠ ∅`). `_sub_top`
    clamps each `w_{t+1}`-bit block `[lo, hi]` to `[max(lo, C(p, t + 1)), min(hi, hi_cap)]` and splits across
    `r_{t+1}`-bit sub-blocks (`step_r = 2^{r_{t+1}}`). On each sub-block `[rlo, rhi]`, `_shift_blk` maps
    `x ↦ (x − C(p, t + 1)) mod 2^{r_{t+1}}` (emitting the full sub-block `[0, 2^{r_{t+1}} − 1]` on wrap-around, or
    exact `[ylo, yhi]` otherwise) and unions the shifted image `[ylo + 2^{sj}, yhi + 2^{sj}]` (clamped to `step_r − 1`)
    for every `sj ∈ shifts_in` (both newly folded and inherited shifts `< r_{t+1}`). Because high bits `≥ r_{t+1}` of
    `s_bus` are unmodified (`Rule 2`), adding `off + off_r` preserves the exact high prefix, so every reachable
    post-transition bus value `s'_bus` lies in the pre-hull interval union and hence in the monotone enclosing hulls
    of `split_blocks_c` / `merge_iv_c`, and step `p − 1` reduces mod `2^{b_{p−1}}`. ∎

**Exact `Q(m, D)` values for the 10 listed native points:**

| `(m, D)` | `Q(m, D)` | `(m, D)` | `Q(m, D)` |
|---|---:|---|---:|
| `(9, 5)` | `180` | `(29, 15)` | `5,598` |
| `(13, 7)` | `500` | `(33, 17)` | `8,360` |
| `(17, 9)` | `1,136` | `(37, 19)` | `11,979` |
| `(21, 11)` | `2,161` | `(41, 21)` | `16,385` |
| `(25, 13)` | `3,622` | `(45, 23)` | `21,660` |

### 4.4 Reconstruction: `G_R = G_beta(m, D) + w·(4·V(m, r) − 1) + 3·(w − 1)`

Given client state `(q_1, v', q_2, c)` (all already available from `Query` with zero gates) and server answers
`a_1, a_2` (`V(m, r)` blocks of `w` bits each), `build_reconstruct(m, D, w)` has three stages:

1. **Scalar reconstruction coefficients `β_1(E), β_2(E)` (`G_beta(m, D)` gates):**
   - *Threshold popcount DP (`add_threshold_popcount`, `2·(14·r^2 + 4·r)` gates):*
     For `q = q_1` and independently for `q = q_2`, compute `ge_j[t] = 1[|q_j| ≥ t]` for all
     `t ∈ [D − r, D + r] = [r + 1, 3r + 1]` via the monotone dynamic program
     `dp[i, t] = 1[|q_{0..i−1}| ≥ t]` for `i = 1, …, m = 4r + 1` and `t ∈ [max(1, i − 3r), min(i, 3r + 1)]`:
     - `i = 1, t = 1`: `dp[1, 1] = q_0` (`0` gates).
     - `2 ≤ i ≤ 3r + 1`: `dp[i, 1] = dp[i − 1, 1] ∨ q_{i − 1}` (`1` gate),
       `dp[i, i] = dp[i − 1, i − 1] ∧ q_{i − 1}` (`1` gate), and for each of the `i − 2` interior `t ∈ [2, i − 1]`,
       `dp[i, t] = dp[i − 1, t] ∨ (dp[i − 1, t − 1] ∧ q_{i − 1})` (`2` gates). Row `i` uses `2 + 2(i − 2) = 2i − 2`
       gates, summing over `i = 2, …, 3r + 1` to `Σ_{k=1}^{3r} 2k = 3r(3r + 1) = 9r^2 + 3r` gates.
     - `i = 3r + 1 + j` (`j = 1, …, r`): `t ∈ [j + 1, 3r + 1]` has `3r + 1 − j` states, all strictly interior
       (`2 ≤ t < i`), using `2(3r + 1 − j)` gates each, summing to `2·(r(3r + 1) − r(r + 1)/2) = 5r^2 + r` gates.
     Exact total per server: `(9r^2 + 3r) + (5r^2 + r) = 14r^2 + 4r` gates; across both `q_1` and `q_2`:
     `2·(14r^2 + 4r)` gates.
   - *Coordinate membership-and-query indicators `vq_1, vq_0` (`2m` gates):*
     For each `p ∈ [m]`, compute `vq_1[p] = (¬v'_p) ∧ q_{1, p} = 1[p ∈ S ∧ q_{1, p} = 1]` (`table = 0b0010` on
     `(v'_p, q_{1, p})`, `1` gate) and `vq_0[p] = (¬v'_p) ∧ q_{2, p} = (¬v'_p) ∧ (¬q_{1, p}) = 1[p ∈ S ∧ q_{1, p} = 0]`
     (`table = 0b0010` on `(v'_p, q_{2, p})`, `1` gate). Total: `2m` gates.
   - *Combined subset-weight indicators `poh[E][k]` (`Σ_{s=2}^{r} C(m, s)·(3s − 1)` gates):*
     Define `poh[E][k] = 1[E ⊆ S ∧ |E ∩ supp(q_1)| = k]` for `1 ≤ |E| = s ≤ r` and `0 ≤ k ≤ s`.
     - For `s = 1`, `E = {p}`: `poh[{p}] = [vq_0[p], vq_1[p]]` (`0` gates).
     - For `2 ≤ s ≤ r`, write `E = E' ∪ {p}` with `p = max(E)`:
       `poh[E][0] = poh[E'][0] ∧ vq_0[p]` (`1` gate),
       `poh[E][s] = poh[E'][s − 1] ∧ vq_1[p]` (`1` gate), and for each `k ∈ {1, …, s − 1}`,
       `poh[E][k] = (poh[E'][k] ∧ vq_0[p]) ∨ (poh[E'][k − 1] ∧ vq_1[p])` (`3` gates).
       Each `E` of size `s` uses `2 + 3(s − 1) = 3s − 1` gates, totaling `Σ_{s=2}^{r} C(m, s)·(3s − 1)` gates.
   - *Threshold dot-products for `β_1(E), β_2(E)` (`Σ_{s=1}^{r} C(m, s)·(4s + 2)` gates):*
     - For `E = ∅`: `β_1(∅) = ge_1[D]`, `β_2(∅) = ge_2[D]` (`0` gates).
     - For `1 ≤ |E| = s ≤ r`, by Lemma 3:
       `β_1(E) = ∨_{k=0}^{s} (poh[E][k] ∧ ge_1[D − s + 2k])` and
       `β_2(E) = ∨_{k=0}^{s} (poh[E][k] ∧ ge_2[D + s − 2k])`.
       Since all thresholds `D ± (s − 2k)` lie in `[r + 1, 3r + 1] ⊆ [2, m − 1]`, every `ge_j[·]` is a distinct
       non-constant gate wire, so each server uses `(s + 1)` ANDs and `s` ORs (`2s + 1` gates), giving `4s + 2` gates
       per `E` across both servers.

   No two gates share identical input pairs across the four sub-stages (distinct input wire sets `q_1`, `q_2`,
   `(v', q_j)`, `poh[E']` vs. `vq_b[max(E)]`, and `poh[E][k]` vs. `ge_j[·]`), giving exact

       G_beta(m, D) = 2·(14·r^2 + 4·r) + 2·m + Σ_{s=2}^{r} C(m, s)·(3s − 1) + Σ_{s=1}^{r} C(m, s)·(4s + 2).

2. **Bitwise accumulator (`w·(4·V(m, r) − 1)` gates):**
   For each copy `cp ∈ [w]` independently, compute `a_{1, E}[cp] ∧ β_1(E)` and `a_{2, E}[cp] ∧ β_2(E)` (`2·V(m, r)`
   ANDs) and XOR all `2·V(m, r)` masked bits together (`2·V(m, r) − 1` XORs). Note that unlike un-folded FD PIR,
   neither `β_1(∅) = 1[|q_1| ≥ D]` nor `β_2(∅) = 1[|q_2| ≥ D]` is constant (all four pairs `(0, 0), (0, 1), (1, 0),
   (1, 1)` occur as `q_1` varies over `{0, 1}^m` for any fixed `|S| = D ≥ 5`), so all `2·V(m, r)` AND gates are
   necessary. Total: `w·(4·V(m, r) − 1)` gates.

3. **Copy selection (`3·(w − 1)` gates):**
   Select bit `c ∈ [w]` of `acc` using the standard `w`-way reference multiplexer tree `M(w, 1)` (`3·(w − 1)` gates).

Summing stages 1–3 gives exact `G_R = G_beta(m, D) + w·(4·V(m, r) − 1) + 3·(w − 1)`.

## 5. No-padding verification (`rules.md` §5) and local ODC audit

Every listed native point satisfies all five no-padding rules of §5:
1. **No unused stored bits:** Every block `u ∈ {0, 1}^{m − 1}` holds `T[u] = f(y_hi(u))` with `|y_hi(u)| ≥ D`,
   depends on `C(|y_hi(u)|, D) ≥ 1` database bits, and is read and forwarded in full when `q = u‖0` (`E = ∅`).
2. **No ignored or duplicate message bits:** Every bit of `q_j ∈ {0, 1}^m` is uniformly independent and enters
   `Answer_j`; every block of `a_j` (`V(m, r)` distinct folded addresses) enters `Reconstruct` with a distinct
   non-constant coefficient `β_j(E)`.
3. **No removable gates or reads (ODC-verified):** Using the shipped scanner `checkers/odc_scan.py`:
   - `build_query` (restricted ODC over all valid ranks and coins): **0 removable gates** on `(9, 5)` (`180` gates)
     and `(13, 7)` (`500` gates).
   - `build_answer` (**full-wire** ODC over all `2^9` queries): **0 removable gates** on `(9, 5)` (`16` gates).
   - `add_antipodal_betas_both` (**full-wire** ODC over all `126 × 512 = 64,512` `(S', q_1)` pairs with exact
     protocol relation `q_2 = q_1 ⊕ ~v'`): **0 removable gates** on `(9, 5)` (`740` gates).
   - `build_preprocess_1bit` (**full-wire** ODC): **0 removable gates** on `(5, 3)` (`18` gates).
   - `costs.py` exposes `native_points()`, `direct_sums()`, and `small_case_test()`, which exhaustively evaluates `build_query(9, 5)` on **every** valid `(rank, coin)` input pair (`126 × 512 = 64,512` pairs, satisfying §8.5 every-input testing), verifies `build_query` across all `378,868` ranks of `D ∈ {5, 7, 9, 11}`
     with **100% branch coverage** (`17/17` branches of `build_unrank` across all 10 `PARAMS`), verifies strict
     invariants (I1)–(I3) on `D ∈ {5, 7}`, checks exact `Z(m, D)`, `G_A`, `G_beta`, `G_R`, and runs end-to-end PIR
     simulation on `(9, 5)` with `w = 4`.
4. **No static duplicate reads:** Proved in §4.2 (`|E_1 △ E_2| ≤ D − 1 < m ⇒ addr(E_1) ≠ addr(E_2)` for all `E_1 ≠ E_2`).
5. **No error-only subcircuits:** `ε_c = ε_p = 0` (perfect).

## 6. Native points and headline direct sum at `n = 10^14`

`costs.py` declares 10 native points `m9D5, m13D7, …, m45D23` (odd `D ∈ {5, 7, …, 23}`, `m = 2D − 1`) and 5
Pareto-optimal nominated direct sums at `k = 14` (`n = 10^14`). The two headline native points are:

- **`m33D17`** (`m = 33, D = 17, r = 8`): `n0 = 38,233,804,308,480`, `S = 140,737,488,355,328`,
  `R = B = 19,548,046`, `U = 640,550,371,328`, `G_A = 64`, `G_P = 1,742,562,628,796,416`,
  `C_q = 33`, `C_a = 640,550,371,328`, `G_Q = 8,360`, `G_R = 2,563,264,036,409`.
- **`m29D15`** (`m = 29, D = 15, r = 7`): `n0 = 2,541,445,447,680`, `S = 8,796,093,022,208`,
  `R = B = 2,182,396`, `U = 71,512,752,128`, `G_A = 56`, `G_P = 93,819,713,617,920`,
  `C_q = 29`, `C_a = 71,512,752,128`, `G_Q = 5,598`, `G_R = 286,154,591,002`.

Under the §5.3 nominated direct sum `2·m33D17 + 10·m29D15` (`2·n_{X} + 10·n_{Y} = 101,882,063,093,760 ≥ 10^{14}`),
exact scored costs at `n = 10^{14}` are:

- **`W = 1,996,228,264,624`** (`25.05×` lower than Half-DB `50.00T` within `S ≤ 4n`)
- **`S = 369,435,906,932,736`** (`3.6944n ≤ 4n`)
- **`C = 1,996,228,263,998`**
- **`L = 7,988,073,997,484`**
- **`P = 4,792,758,300,704,768`** (`47.93n`, `180×` lower than `m41D11` `863P`).

## 7. Relation to published work

- **Source.** Odd-degree binary finite-difference two-server PIR with 4 KiB block packing follows Henzinger–Ragavan
  and the challenge's baseline `fd-table-4KiB` scheme (whose uniform structural unranker `build_unrank` is adapted
  here to complement degree `D' = D − 1` with `m − D' = D ≥ 5`, eliminating Rule 5b completely).
- **What is new here.** Exploiting the antipodal parity property of `m = 2D − 1` (`|y| + |~y| = 2D − 1`) folds
  every evaluation table entry `{y, ~y}` onto its unique weight-`≥ D` representative via the F₂-linear map `fold`,
  halving storage `S` to `w·2^{m−1}` with zero wasted blocks, zero preprocessing overhead, a `2(m − 1)`-gate server
  answer circuit, and a 0-ODC monotone threshold-popcount + combined subset-weight reconstruction circuit (`G_beta`).
  Together with `2·m33D17 + 10·m29D15`, this reduces server work `W` inside the `S ≤ 4n` budget from `50.00T` to
  `1.996T` (**25.05×** improvement).
