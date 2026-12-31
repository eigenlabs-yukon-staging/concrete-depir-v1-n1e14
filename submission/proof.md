# Balanced parity-split two-server PIR with 4 KiB records

> Written against `rules.md` revision 6.4, sections 2 to 8. For any integer `k ≥ 3`, partitioning `2k` blocks of
> `w = 32768` bits (`n0 = 2kw` bits) into two `k`-block halves and storing all `2^{k − 1}` odd-weight block XORs
> of one half alongside all `2^{k − 1} − 1` nonzero even-weight block XORs of the other half on each server yields
> a symmetric, perfectly correct, perfectly private two-server PIR scheme with `S_j = (2^k − 1)·w`, `R_j = B_j = 2`
> reads (`W ≈ n0 / k`), `G_A,j = 2k − 4` answer gates (an exact in-bounds decrementer irreducible even under `u = 0`
> client masking), and `G_P,j = (2^k − 3)·w` preprocessing XORs. Together with the `k = 1` base case (`n0 = 2w`,
> `S_j = w`, `R_j = 1`, `W = 0.5·n0`, half-database download with factored-chunk reconstruction), nominated §5.3
> direct sums at `n = 10^{14}` simultaneously improve three storage-budget records (`rules.md` §6.2) over Half-DB
> (`50.00T`):
> - **`W` within `S ≤ 2n` (Headline, `31,140,385·P5 + 342,544,246·P4`):** **`W = 24,491,352,996,510`** (`2.04×` lower, `S = 2.000000n`),
> - **`W` within `S ≤ 1.1n` (`457,763,671·P3 + 152,587,894·P1`):** **`W = 35,000,915,580,590`** (`−30.0%`, `S = 1.100000n`),
> - **`W` within `S ≤ 1.0n` (`381,469,726·P3 + 381,469,729·P1`):** **`W = 37,500,762,982,460`** (`−25.0%`, `S = 1.000000n`).
>
> Every cost below is exact and closed-form for the explicit circuits described; `costs.py` evaluates the cost
> theorem (§5) and lists the 5 native points (`P1, P3, P4, P5, P6`) and 5 nominated direct sums (§6).

Notation. `w = 32768 = 2^{15}` (`p_w = 15`, one block). `[N] = {0, …, N − 1}`. For `u ∈ {0, 1}^b`, `int(u) = Σ_{j=0}^{b−1} u_j 2^j`
and `|u|` is its Hamming weight. All bit arithmetic is over F₂; `⊕` is XOR.

## 0. The theorem

**Theorem.** Let `k ∈ {1} ∪ {k ∈ ℤ : k ≥ 3}`, with `w = 32768 = 2^{15}` (`p_w = 15`). There is a two-server PIR
scheme for databases of `n0 = 2kw` bits, with perfect correctness (`ε_c = 0`) and perfect one-server privacy
(`ε_p = 0`), whose per-server quantities (identical on servers `j ∈ {1, 2}`) and client gate counts are:

- **Case `k = 1` (Half-DB base case, `n0 = 2w = 65,536`):**
  `S_j = w`, `R_j = B_j = 1`, `U_j = w`, `G_A,j = 0`, `G_P,j = 0`, `C_q,j = 0`, `C_a,j = w`, `G_Q = 0`, and
  `G_R = 2·(2w) + 2^9 + 2^9 − 7 = 132,089` (Factored-Chunk MUX with `p_{lo} = p_{hi} = 8`).

- **Case `k ≥ 3` (Balanced Parity-Split, `b = k − 1 ≥ 2`, `n0 = 2kw`):**

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `(2^k − 1)·w` |
| `R_j` (read nodes) | `2` |
| `B_j` (distinct blocks read) | `2` |
| `U_j` (distinct stored bits used) | `2w` |
| `G_A,j` (answer gates) | `2k − 4` |
| `G_P,j` (preprocessing gates) | `(2^k − 3)·w` |
| `C_q,j`, `C_a,j` (message lengths) | `2(k − 1)`, `2w` |

and, for the client (with `p_{lo} = ⌊p_w / 2⌋ = 7`, `p_{hi} = p_w − p_{lo} = 8`),

    G_Q = D_{oh}^-(k) + 2(k − 1),
    G_R = 2(k − 2) + (2^{p_{lo} + 1} − 4) + 4·(2w + 2^{p_{hi} + 1} − 3) + 7
        = 2k + 8w + 2^{p_{lo} + 1} + 8·2^{p_{hi}} − 13 = 2k + 264,435,

where, with `nb = ⌈log₂ k⌉`,

    D_{oh}^-(k) = Σ_{j=0}^{nb − 2} ( ⌊(k − 1 + 2^j) / 2^{j + 1}⌋ + ⌊(k − 2 + 2^j) / 2^{j + 1}⌋ − [k − 2 ≥ 2^j ∧ 3·2^j ≥ k] ).

## 1. The scheme

### 1.1 Base case `k = 1` (`n0 = 2w = 2^{16}`)

Split the `2w` database bits into two `w`-bit blocks `X_0 = x[0 .. w − 1]` and `X_1 = x[w .. 2w − 1]`. Server 1
stores `X_0` (`S_1 = w`, `G_P,1 = 0`), Server 2 stores `X_1` (`S_2 = w`, `G_P,2 = 0`). The client sends empty
queries (`C_q = 0`, `G_Q = 0`). Each server reads its single stored block at hard-wired address `0` (`R_j = B_j = 1`,
`U_j = w`, `G_A,j = 0`) and forwards it (`C_a,j = w`). The client concatenates `(a_1, a_2)` (`2^{16}` bits) and
selects bit `i ∈ [2^{16}]` using the Factored-Chunk multiplexer of §4.4 (`p_{lo} = p_{hi} = 8`, `G_R = 132,089`).

### 1.2 General case `k ≥ 3` (`b = k − 1 ≥ 2`, `n0 = 2kw`)

**Index layout.** View `x ∈ {0, 1}^{2kw}` as two halves `h ∈ {0, 1}`, each holding `k` blocks `X^{(h)}_0, …, X^{(h)}_{k − 1} ∈ {0, 1}^w`,
at bit index `i = ((2·pos + h) · 2^{15}) + c` with `c ∈ [w]`, `h ∈ {0, 1}`, and `pos ∈ [k]`. Because
`⌈log₂(2k·2^{15})⌉ = 15 + 1 + ⌈log₂ k⌉`, the unsigned binary index `i` splits by **pure wiring** (`0` gates) into:
- `c = i[0 .. 14]` (`15` bits, further split by wiring into `col_{lo} = c[0 .. 6]` and `col_{hi} = c[7 .. 14]`),
- `h = i[15]` (`1` bit, half selector), and
- `pos = i[16 .. 15 + nb]` (`nb = ⌈log₂ k⌉` bits, block index in `[k]`).

**Odd and even linear-combination tables.** For any `b`-bit vector `u = (u_0, …, u_{b − 1}) ∈ {0, 1}^b`, define two
`k`-bit parity-completed vectors:

    v_{odd}(u)  = (u_0, …, u_{b − 1}, 1 ⊕ ⊕_{j=0}^{b − 1} u_j)  ∈ {0, 1}^k   (odd Hamming weight),
    v_{even}(u) = (u_0, …, u_{b − 1},     ⊕_{j=0}^{b − 1} u_j)  ∈ {0, 1}^k   (even Hamming weight).

The map `u ↦ v_{odd}(u)` is a bijection onto all `2^b` odd-weight vectors of `{0, 1}^k`, and `u ↦ v_{even}(u)` is a
bijection onto all `2^b` even-weight vectors, with `v_{even}(u) = 0^k ⟺ u = 0^b`. For any `k` blocks
`A = (A_0, …, A_{k − 1})`, let

    Odd(A)[int(u)]     = ⊕_{j : v_{odd}(u)_j = 1}  A_j   for u ∈ {0, …, 2^b − 1}   (2^b blocks),
    Even(A)[int(u) − 1] = ⊕_{j : v_{even}(u)_j = 1} A_j   for u ∈ {1, …, 2^b − 1}   (2^b − 1 blocks).

**Stored structures (both servers have identical size `S_j = (2^k − 1)·w`, `2^k − 1` contiguous blocks):**
- **Server 1 (`DS_1`):** blocks `[0, 2^b − 1]` store `Odd(X^{(0)})`; blocks `[2^b, 2^{b + 1} − 2]` store `Even(X^{(1)})`.
- **Server 2 (`DS_2`):** blocks `[0, 2^b − 2]` store `Even(X^{(0)})`; blocks `[2^b − 1, 2^{b + 1} − 2]` store `Odd(X^{(1)})`.

**Query.** Define the `(k − 1)`-bit shifted indicator `e^*_{pos} ∈ {0, 1}^b` by `e^*_{pos} = e_{pos}` if `pos < k − 1`
and `e^*_{k − 1} = 0^b`. The client draws two independent uniform masks `z_0, z_1 ∈ {0, 1}^b` (`2b = 2(k − 1)` fair
coins), computes `q_{1, e} = z_1 ⊕ e^*_{pos}` and `q_{2, e} = z_0 ⊕ e^*_{pos}`, sends `q_1 = (z_0, q_{1, e})` to
Server 1 and `q_2 = (q_{2, e}, z_1)` to Server 2 (`C_q,j = 2(k − 1)` bits each), and retains `(h, c, q_{1, e}, q_{2, e})`
in its state (`0` extra gates).

**Answer.**
- **Server 1** on `(q_{1, o}, q_{1, e})`: reads block `int(q_{1, o})` (constant base `0`, `a_{1, 0} = Odd(X^{(0)})[int(q_{1, o})]`)
  and reads block `2^b + addr_{even}(q_{1, e})` (constant base `2^b`, `a_{1, 1} = Even(X^{(1)})[addr_{even}(q_{1, e})]`),
  forwarding `(a_{1, 0}, a_{1, 1})` (`2w` bits).
- **Server 2** on `(q_{2, e}, q_{2, o})`: reads block `addr_{even}(q_{2, e})` (constant base `0`, `a_{2, 0} = Even(X^{(0)})[addr_{even}(q_{2, e})]`)
  and reads block `(2^b − 1) + int(q_{2, o})` (constant base `2^b − 1`, `a_{2, 1} = Odd(X^{(1)})[int(q_{2, o})]`),
  forwarding `(a_{2, 0}, a_{2, 1})` (`2w` bits).

Here `addr_{even} : {0, 1}^b → {0, …, 2^b − 2}` maps every nonzero `u ∈ {1, …, 2^b − 1}` to `u − 1` and maps
`u = 0^b` to `2^{b − 1} − 1 ∈ [0, 2^b − 2]`.

**Reconstruction.** The client computes `nz_0 = ∨_{j=0}^{b − 1} q_{2, e, j} = [q_{2, e} ≠ 0^b]` and
`nz_1 = ∨_{j=0}^{b − 1} q_{1, e, j} = [q_{1, e} ≠ 0^b]`, selects bit `c` from each of the four `w`-bit blocks
`(a_{1, 0}, a_{1, 1}, a_{2, 0}, a_{2, 1})` to obtain `(b_{1, 0}, b_{1, 1}, b_{2, 0}, b_{2, 1})`, computes
`r_0 = b_{1, 0} ⊕ (nz_0 ∧ b_{2, 0})` and `r_1 = b_{2, 1} ⊕ (nz_1 ∧ b_{1, 1})`, and outputs `MUX(h, r_0, r_1)`.

## 2. Correctness

**Case `k = 1`:** Server 1 returns `X_0` and Server 2 returns `X_1`, so bit `i` of `(a_1, a_2)` equals `x_i`
identically (`ε_c = 0`).

**Case `k ≥ 3`:** We first prove the fundamental parity-split identity:

**Lemma 1.** For every `pos ∈ [k]` and every `z ∈ {0, 1}^b`,
`v_{odd}(z) ⊕ v_{even}(z ⊕ e^*_{pos}) = e_{pos}`.

*Proof.*
- If `pos < k − 1`: `u' = z ⊕ e_{pos}` differs from `z` in bit `pos` alone, so `|u'| ≡ |z| + 1 (mod 2)`. Hence
  `v_{even}(u')_{k − 1} = ⊕_j u'_j = 1 ⊕ ⊕_j z_j = v_{odd}(z)_{k − 1}`, so bit `k − 1` cancels in the XOR while
  bits `0 .. b − 1` XOR to `z ⊕ (z ⊕ e_{pos}) = e_{pos}`.
- If `pos = k − 1`: `u' = z ⊕ 0^b = z`, so bits `0 .. b − 1` cancel in the XOR while bit `k − 1` XORs to
  `(1 ⊕ ⊕_j z_j) ⊕ (⊕_j z_j) = 1`, giving `e_{k − 1}`. ∎

Now fix any database `x`, index `i` (i.e., `h, pos, c`), and coins `(z_0, z_1)`.
- For Half 0 (`h = 0`): `b_{1, 0} = Odd(X^{(0)})[int(z_0)][c]`. If `q_{2, e} = z_0 ⊕ e^*_{pos} = 0^b`, then
  `nz_0 = 0` and `v_{even}(q_{2, e}) = 0^k`, so `nz_0 ∧ b_{2, 0} = 0 = ⟨v_{even}(q_{2, e}), X^{(0)}[·][c]⟩`. If
  `q_{2, e} ≠ 0^b`, then `nz_0 = 1` and `addr_{even}(q_{2, e}) = int(q_{2, e}) − 1`, so
  `nz_0 ∧ b_{2, 0} = Even(X^{(0)})[int(q_{2, e}) − 1][c] = ⟨v_{even}(q_{2, e}), X^{(0)}[·][c]⟩`. By Lemma 1,
  `r_0 = ⟨v_{odd}(z_0) ⊕ v_{even}(z_0 ⊕ e^*_{pos}), X^{(0)}[·][c]⟩ = X^{(0)}_{pos}[c]`.
- By identical reasoning with `(z_1, q_{1, e}, nz_1)` on Half 1, `r_1 = X^{(1)}_{pos}[c]`.

Therefore `MUX(h, r_0, r_1) = X^{(h)}_{pos}[c] = x_i` on every execution (`ε_c = 0`, perfect).

## 3. Privacy

- **Case `k = 1`:** Queries are empty (`0` bits), so statistical distance is `0` (`ε_p = 0`).
- **Case `k ≥ 3`:** Server 1 sees `q_1 = (z_0, z_1 ⊕ e^*_{pos})`. Because `z_0` and `z_1` are independent uniform
  strings in `{0, 1}^b`, for every fixed `(h, pos, c)` the pair `(z_0, z_1 ⊕ e^*_{pos})` is uniform on `{0, 1}^{2b}`,
  independent of `i`. Symmetrically, Server 2 sees `q_2 = (z_0 ⊕ e^*_{pos}, z_1)`, which is uniform on `{0, 1}^{2b}`,
  independent of `i`. Thus statistical distance is `0` for every server and every pair of indices (`ε_p = 0`, perfect).

## 4. Circuits and exact gate counts

### 4.1 Preprocessing: `G_P,j = 0` (`k = 1`), `G_P,j = (2^k − 3)·w` (`k ≥ 3`)

For `k = 1`, each server stores its `w` database bits directly (`G_P,j = 0`).
For `k ≥ 3`, each server preprocesses one `k`-block odd table and one `k`-block even table independently across
the `w` bit positions (`b = k − 1 ≥ 2`):

1. **Even table (`2^b − 1` XOR gates per bit):** Let `Y_j = A_j ⊕ A_{k − 1}` for `j = 0, …, b − 1` (`b` XORs).
   For any `u ∈ {1, …, 2^b − 1}`, `⊕_{j : u_j = 1} Y_j = (⊕_{j : u_j = 1} A_j) ⊕ (|u| mod 2)·A_{k − 1} = ⊕_{j : v_{even}(u)_j = 1} A_j`
   identically! Weight-1 `u = 2^j` outputs `Y_j` (`0` extra gates); each `u` with `|u| ≥ 2` (`2^b − 1 − b` subsets)
   computes `outs[u] = outs[u ⊕ lowbit(u)] ⊕ outs[lowbit(u)]` (`1` XOR gate each). Exact total: `b + (2^b − 1 − b) = 2^b − 1`
   XOR gates per bit.
2. **Odd table (`2^b − 2` XOR gates per bit):** Compute `Z_j = A_j ⊕ A_{k − 1}` for `j = 0, …, b − 2` (`b − 1`
   XORs; note `j = b − 1` is omitted because every subset `u` with `|u| ≥ 2` has `min(supp(u)) ≤ b − 2`). Weight-0
   (`u = 0`) wires `A_{k − 1}` (`0` gates); weight-1 (`u = 2^j`) wires `A_j` (`0` gates); every `u` with `|u| ≥ 2`
   (`2^b − 1 − b` subsets) lets `p_0 = min(supp(u)) ≤ b − 2` and computes `outs[u] = outs[u ⊕ 2^{p_0}] ⊕ Z_{p_0}`
   (`1` XOR gate each, flipping both bit `p_0` and parity bit `k − 1`). Exact total: `(b − 1) + (2^b − 1 − b) = 2^b − 2`
   XOR gates per bit. Every `Z_j` (`j ≤ b − 2`) feeds `outs[2^j + 2^{b − 1}]`.

Across all `w` independent bit positions, each server uses `((2^b − 1) + (2^b − 2))·w = (2^k − 3)·w` XOR gates.

### 4.2 Answer: `G_A,j = 0` (`k = 1`), `G_A,j = 2k − 4` (`k ≥ 3`)

For `k = 1`, `R_j = B_j = 1`, `U_j = w`, `G_A,j = 0` (hard-wired address `0`).
For `k ≥ 3`, the odd half uses `q_{j, o}` directly as a `b`-bit unsigned address (`0` gates, constant base `0` on
Server 1 and `2^b − 1` on Server 2). The even half computes `addr_{even}(u)` on `u = q_{j, e} ∈ {0, 1}^b` (`b = k − 1 ≥ 2`)
with constant base `2^b` on Server 1 and `0` on Server 2:

- `addr_0 = ¬u_0` (`1` standalone NOT gate directly feeding bit `0` of the read address; exempt from NOT-absorption
  under `rules.md` §5 kind 3).
- If `b = 2` (`k = 3`): `addr_1 = u_0 ∧ u_1` (`1` gate). Total: `2 = 2k − 4` gates.
- If `b ≥ 3` (`k ≥ 4`):
  - `addr_1 = XNOR(u_0, u_1) = u_1 ⊕ ¬u_0` (`1` gate),
  - `z_2 = NOR(u_0, u_1) = ¬u_0 ∧ ¬u_1` (`1` gate),
  - for `j = 2, …, b − 2`: `addr_j = u_j ⊕ z_j` (`1` gate) and `z_{j + 1} = z_j ∧ ¬u_j` (`1` gate) (`2(b − 3)` gates),
  - `addr_{b − 1} = u_{b − 1} ∧ ¬z_{b − 1}` (`1` gate).
  Total: `1 + 1 + 1 + 2(b − 3) + 1 = 2b − 2 = 2k − 4` gates.

**Correctness and in-bounds property of `addr_{even}(u)`:** By induction `z_j = [u_0 = … = u_{j − 1} = 0]` is the
exact borrow into bit `j` of `u − 1`. For every `u ∈ {1, …, 2^b − 1}`, bits `0 .. b − 2` equal `(u − 1)[0 .. b − 2]`,
and whenever `z_{b − 1} = 1` on `u ≠ 0^b` we necessarily have `u_{b − 1} = 1`, so `u_{b − 1} ∧ ¬z_{b − 1} = u_{b − 1} ⊕ z_{b − 1} = (u − 1)_{b − 1}`
identically, giving `addr_{even}(u) = u − 1 ∈ [0, 2^b − 2]`. At `u = 0^b`, `z_j = 1` for all `j`, so `addr_0 = … = addr_{b − 2} = 1`
and `addr_{b − 1} = 0 ∧ 0 = 0`, yielding `addr_{even}(0^b) = 2^{b − 1} − 1 ∈ [0, 2^b − 2]` (strictly in bounds!).
Because the odd and even tables occupy disjoint block intervals on each server, the `2` read nodes are always
pairwise distinct (`B_j = R_j = 2`, `U_j = 2w`).

**Irreducibility even under `u = 0^b` client masking:** On the active domain `U^+ = {1, …, 2^b − 1}` where
`nz = 1`, `addr_0 = ¬u_0` is unique among `{0, 1, u_j, ¬u_j}` and directly feeds a read address; for `b = 2`,
`addr_1 = u_0 ∧ u_1` takes `(0, 0, 1)` on `(01, 10, 11)`, distinct from `{0, 1, u_0, ¬u_0, u_1, ¬u_1}`; for `b ≥ 3`,
`addr_1 = XNOR(u_0, u_1)` depends nonlinearly on `(u_0, u_1)` on `U^+`, each `z_j` (`2 ≤ j ≤ b − 1`) evaluates to `1`
on `u = 2^{b − 1} ∈ U^+` and flips `addr_{b − 1}` whenever any `u_i` (`i < j`) is toggled, each `addr_j = u_j ⊕ z_j`
depends strictly on both `u_j` and `z_j`, and `addr_{b − 1} = u_{b − 1} ∧ ¬z_{b − 1}` depends strictly on both
`u_{b − 1}` and `z_{b − 1}` on `U^+`. Full-wire ODC scans confirmed **0 removable gates** on both `{0, 1}^b` AND
the masked domain `U^+ = {1, …, 2^b − 1}` for all `b ∈ {2, 3, 4, 5}`.

### 4.3 Query: `G_Q = 0` (`k = 1`), `G_Q = D_{oh}^-(k) + 2(k − 1)` (`k ≥ 3`)

For `k = 1`, `G_Q = 0`. For `k ≥ 3`, `build_query(k)` receives `pos ∈ [k]` (`nb = ⌈log₂ k⌉` wires `x_0, …, x_{nb − 1}`)
and independent uniform coins `z_0, z_1 ∈ {0, 1}^b` (`b = k − 1`), builds signed literals `e^*_0, …, e^*_{k − 2}`
(`e^*_r = [pos = r]`, omitting `r = k − 1`), and emits `q_{1, e, j} = z_{1, j} ⊕ e^*_j` and `q_{2, e, j} = z_{0, j} ⊕ e^*_j`
(`2(k − 1)` two-input XOR/XNOR gates absorbing every literal polarity with zero standalone NOTs).

**Exact prefix one-hot decoder (`D_{oh}^-(k)` gates):** Starting from `states = [(0, ONE)]`, for `j = nb − 1` down
to `0` (`step = 2^j`), replace each `(val, lit)` in `states` (`val < k − 1`) by:
- `(val, lit)` unchanged (`0` gates) if `val + 2^j ≥ k` (bit `j` is necessarily `0` in `[0, k)` for this prefix);
- otherwise (`val + 2^j < k`): always emit the left child `(val, lit ∧ ¬x_j)` (`1` gate for `j ≤ nb − 2`, `0` gates
  at `j = nb − 1` where `lit = ONE`); and if `val + 2^j < k − 1` (so the right child is not the omitted final value
  `k − 1`), emit the right child `(val + 2^j, x_j)` (`0` gates) when `val = 0 ∧ 3·2^j ≥ k` (since every prefix
  `val' ≥ 2^{j + 1}` has `val' + 2^j ≥ 3·2^j ≥ k`, making `val = 0` the unique reachable prefix with `x_j = 1`),
  or `(val + 2^j, lit ∧ x_j)` (`1` gate for `j ≤ nb − 2`) otherwise.

*Exact gate count:* At `j = nb − 1`, `lit = ONE` emits `0` gates. At each `j ∈ {0, …, nb − 2}`, the reachable
prefixes are `val = q·2^{j + 1}`: exactly `⌊(k − 1 + 2^j) / 2^{j + 1}⌋` satisfy `val + 2^j < k` (each emitting 1
left-child gate), exactly `⌊(k − 2 + 2^j) / 2^{j + 1}⌋` satisfy `val + 2^j < k − 1` (each emitting 1 right-child
gate), minus `1` when `val = 0` emits a right child (`2^j ≤ k − 2`) and `3·2^j ≥ k`. All gate input pairs across
levels are distinct, giving exact `D_{oh}^-(k)` gates and `G_Q = D_{oh}^-(k) + 2(k − 1)` (e.g., `G_Q(3) = 5`,
`G_Q(4) = 9`, `G_Q(5) = 13`, `G_Q(6) = 16`).

### 4.4 Reconstruction: `G_R(1) = 132,089`, `G_R(k) = 2k + 264,435` (`k ≥ 3`)

- **Case `k = 1`:** Standard Factored-Chunk multiplexer on `2^{16}` bits (`p_{lo} = 8, p_{hi} = 8`): power-of-two
  one-hot decoder on `col_{lo}` (`2^9 − 4 = 508` gates), `256` chunk inner products (`256·(2·256 − 1) = 130,816`
  gates), and reference multiplexer tree `M(256, 1)` (`3·255 = 765` gates). Total: `132,089` gates.
- **Case `k ≥ 3` (`w = 2^{15}`, `p_{lo} = 7, p_{hi} = 8`):**
  1. Nonzero flags `nz_0 = ∨_{j=0}^{b − 1} q_{2, e, j}` and `nz_1 = ∨_{j=0}^{b − 1} q_{1, e, j}`: `2(b − 1) = 2(k − 2)` OR gates.
  2. One shared power-of-two one-hot decoder on `col_{lo}` (`7` bits): `2^8 − 4 = 252` gates.
  3. Four factored-chunk selectors on `(a_{1, 0}, a_{1, 1}, a_{2, 0}, a_{2, 1})`: each computes `256` inner products
     of length `128` (`2w − 256` gates) followed by `M(256, 1)` (`3·255` gates), totaling `4·(2w + 2^9 − 3) = 264,180` gates.
  4. Final parity-split combiner `r_0 = b_{1, 0} ⊕ (nz_0 ∧ b_{2, 0})`, `r_1 = b_{2, 1} ⊕ (nz_1 ∧ b_{1, 1})`,
     `out = MUX(h, r_0, r_1)`: `2 + 2 + 3 = 7` gates.
  Exact total: `G_R(k) = 2(k − 2) + 252 + 264,180 + 7 = 2k + 264,435` gates.

## 5. No-padding verification (`rules.md` §5) and local ODC audit

Every listed native point satisfies all five no-padding criteria:
1. **No unused stored bits:** Every block of `Odd(X^{(h)})` and `Even(X^{(h)})` is read and returned on a valid
   uniform query (`q_{odd} = u` or `q_{even} = u ≠ 0^b`) and contributes to the reconstructed output.
2. **No ignored or duplicate message bits:** Every bit of `q_1 = (z_0, z_1 ⊕ e^*_{pos})` and `q_2 = (z_0 ⊕ e^*_{pos}, z_1)`
   is uniformly independent; every returned block enters `Reconstruct` for some `(h, c)`.
3. **No removable gates or reads (ODC-verified):** Using `checkers/odc_scan.py --full`:
   - `build_prep_even_1bit` and `build_prep_odd_1bit`: **0 removable gates** on `k ∈ {3, 4}`.
   - `build_answer_even_addr`: **0 removable gates** on BOTH `{0, 1}^b` AND the masked domain `{1, …, 2^b − 1}`
     for all `k ∈ {3, 4, 5, 6}` (`b ∈ {2, 3, 4, 5}`).
   - `build_query`: **0 removable gates** on `k ∈ {3, 4, 5, 6, 7}`.
   - `Reconstruct` combiner (`nz_0, nz_1, r_0, r_1, MUX`) and Factored-Chunk selector: **0 removable gates** (`k ∈ {3, 4}`).
   - `costs.py` `small_case_test()` verifies all closed-form gate counts (`G_P, G_A, G_Q, G_R`) and runs full
     end-to-end two-server PIR simulation across `k ∈ {1, 3, 4, 5}`.
4. **No static duplicate reads:** Odd and even tables occupy disjoint block ranges on each server (`B_j = R_j = 2`).
5. **No error-only subcircuits:** `ε_c = ε_p = 0` (perfect).

## 6. Native points and headline direct sum at `n = 10^{14}`

`costs.py` lists `P1, P3, P4, P5, P6` and nominates 5 direct sums at `k = 14` (`n = 10^{14}`):

| Candidate at `n = 10^{14}` | `W` | `S` (`S/n`) | `C` | `L` | `P` |
|---|---:|---:|---:|---:|---:|
| **`31,140,385·P5 + 342,544,246·P4` (Headline, `S ≤ 2n`)** | **`24,491,352,996,510`** | **`200,000,000,000,000`** (`2.000n`) | `24,489,795,977,230` | `98,819,468,210,479` | `375,510,204,022,784` |
| `457,763,671·P3 + 152,587,894·P1` (`S ≤ 1.1n`) | `35,000,915,580,590` | `109,999,999,909,888` (`1.100n`) | `35,000,000,053,252` | `141,208,496,308,383` | `184,999,999,766,528` |
| `381,469,726·P3 + 381,469,729·P1` (`S ≤ 1.0n`) | `37,500,762,982,460` | `99,999,999,950,848` (`1.000n`) | `37,500,000,043,012` | `151,266,479,665,621` | `162,499,999,858,688` |
| `179,515,165·P4 + 269,272,749·P3` (`S ≤ 1.5n`) | `29,413,021,338,062` | `149,999,999,975,424` (`1.500n`) | `29,411,764,731,914` | `118,679,630,160,362` | `270,588,235,218,944` |
| `155,701,928·P5 + 186,842,317·P4` (`S ≤ 2.5n`) | `22,450,661,221,156` | `249,999,999,729,664` (`2.500n`) | `22,448,979,640,334` | `90,584,766,817,403` | `477,551,019,819,008` |

## 7. Relation to published work

- **Source.** Storing linear combinations of `k` blocks to answer two-server PIR queries with 1 block read per
  server is the classical linear-table / coded-PIR paradigm (Chor–Goldreich–Kushilevitz–Sudan 1995; Fazeli–Vardy–Yaakobi 2015).
- **What is new here.** Splitting the `2^k` linear combinations of each `k`-block group by Hamming-weight parity
  between the two servers (`2^{k − 1}` odd sums on one server, `2^{k − 1} − 1` nonzero even sums on the other) and
  pairing two complementary halves balances both servers to exact `S_j = (2^k − 1)/(2k) · n0` (halving storage
  relative to replicating all `2^k − 1` sums, achieving the information-theoretic minimum for 1-read-per-server F₂
  linear PIR on `k` blocks). Combined with the `(2k − 4)`-gate in-bounds decrementer (ODC-free even under `u = 0`
  masking), the `(2^k − 3)w`-gate preprocessing DAG, the prefix one-hot query decoder, and factored-chunk client
  reconstruction, this breaks the `W = 0.5n` barrier across all three low-storage budgets `S ≤ 1n` (`37.50T`),
  `S ≤ 1.1n` (`35.00T`), and `S ≤ 2n` (`24.49T`).
