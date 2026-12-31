# Hybrid direct-sum composition of Balanced Parity-Split and Antipodal-Folded `DROP-p0` PIR (`W`-within-`2n` record)

> Written against `rules.md` revision 6.4, sections 2 to 8. We combine two independently proved, perfectly correct,
> perfectly private two-server PIR families under the automatic `rules.md` §5.3 direct-sum conversion:
> - **Part A (Theorem A — Balanced Parity-Split `parity-split-4KiB`, validated in `832eec9`):** integer `k = 1` or
>   `k ≥ 3`, `n0 = 2·k·w`, achieving `S = (7/6)·n0`, `W = (1/3)·n0 + 2` at `P3` (`k = 3`).
> - **Part B (Theorem B — Antipodal-Folded `DROP-p0` `antipodal-drop-p0-4KiB`, validated in `ca39858`):** odd
>   `D ≥ 5`, `m = 2D − 1`, `n0 = w·C(m, D)`, achieving `S = 2.9729·n0`, `W = 0.06152·n0` at `m21D11` (`D = 11`).
>
> Because the chord from `P3` `(1.1667, 0.33334)` to `m21D11` `(2.9729, 0.06152)` in `(S/n0, W/n0)` space has
> slope `ΔW/ΔS = 0.1505` — strictly steeper than `P3 → P4` (`0.1176`) and `P4 → P5` (`0.0750`) — the nominated
> §5.3 direct sum **`274,011,377·P3 + 3,991·m21D11`** at `n = 10^{14}` achieves
> **`W = 20,796,021,054,031`** (`20.796T`, **−15.09%** below pure Parity-Split `24.491T` and **2.404×** below
> Half-DB `50.000T`) within `S = 199,981,349,437,440` (`1.999813n ≤ 2n`), with `C = 20,795,472,412,697`,
> `L = 83,816,834,926,925`, and `P = 1,245,903,362,457,600`.
> Both component theorems, complete circuits, proofs, and no-padding verifications are included verbatim below in
> Parts A and B so this submission is 100% self-contained; `costs.py` evaluates both theorems, lists 11 native
> points (`P1, P3, P4, P5` and `m9D5..m33D17`) plus 5 nominated direct sums, and runs both full small-case suites
> (`470,408` checks, `17/17` branches).

## 0. Direct-sum headline result at `n = 10^{14}` (`rules.md` §5.3)

By Theorem A (Part A below) at `k = 3`, native point `P3` has:
- `n0 = 196,608`, `S_1 = S_2 = 229,376`, `R_1 = R_2 = B_1 = B_2 = 2`, `U_1 = U_2 = 65,536`, `G_A,1 = G_A,2 = 2`,
  `G_P,1 = G_P,2 = 163,840`, `C_q,1 = C_q,2 = 4`, `C_a,1 = C_a,2 = 65,536`, `G_Q = 5`, `G_R = 264,441`, `ε_c = ε_p = 0`.

By Theorem B (Part B below) at `D = 11, m = 21, r = 5`, native point `m21D11` has:
- `n0 = 11,557,797,888`, `S_1 = S_2 = 34,359,738,368`, `R_1 = R_2 = B_1 = B_2 = 21,700`, `U_1 = U_2 = 711,065,600`,
  `G_A,1 = G_A,2 = 155`, `G_P,1 = G_P,2 = 250,821,345,280`, `C_q,1 = C_q,2 = 21`, `C_a,1 = C_a,2 = 711,065,600`,
  `G_Q = 2,161` (`U(21, 10) = 2,140`, exhaustively verified on 100% of all `352,716` ranks), `G_R = 2,845,444,834`,
  `ε_c = ε_p = 0`.

Applying the `rules.md` §5.3 direct sum `274,011,377·P3 + 3,991·m21D11` (`274,011,377·196,608 + 3,991·11,557,797,888 = 100,000,000,180,224 ≥ 10^{14}`) yields exact scored costs at `n = 10^{14}`:

- **`W = 20,796,021,054,031`** (`20.796T`: **−15.09%** below `24.491T` within `S ≤ 2n`, **2.404×** below Half-DB)
- **`S = 199,981,349,437,440`** (`1.999813n ≤ 2n`)
- **`C = 20,795,472,412,697`**
- **`L = 83,816,834,926,925`**
- **`P = 1,245,903,362,457,600`** (`12.46n`).

---

## Part A. Complete self-contained proof of Theorem A (`parity-split-4KiB`, `k = 1` or `k ≥ 3`)

## Balanced parity-split two-server PIR with 4 KiB records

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

### 0. The theorem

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

### 1. The scheme

#### 1.1 Base case `k = 1` (`n0 = 2w = 2^{16}`)

Split the `2w` database bits into two `w`-bit blocks `X_0 = x[0 .. w − 1]` and `X_1 = x[w .. 2w − 1]`. Server 1
stores `X_0` (`S_1 = w`, `G_P,1 = 0`), Server 2 stores `X_1` (`S_2 = w`, `G_P,2 = 0`). The client sends empty
queries (`C_q = 0`, `G_Q = 0`). Each server reads its single stored block at hard-wired address `0` (`R_j = B_j = 1`,
`U_j = w`, `G_A,j = 0`) and forwards it (`C_a,j = w`). The client concatenates `(a_1, a_2)` (`2^{16}` bits) and
selects bit `i ∈ [2^{16}]` using the Factored-Chunk multiplexer of §4.4 (`p_{lo} = p_{hi} = 8`, `G_R = 132,089`).

#### 1.2 General case `k ≥ 3` (`b = k − 1 ≥ 2`, `n0 = 2kw`)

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

### 2. Correctness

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

### 3. Privacy

- **Case `k = 1`:** Queries are empty (`0` bits), so statistical distance is `0` (`ε_p = 0`).
- **Case `k ≥ 3`:** Server 1 sees `q_1 = (z_0, z_1 ⊕ e^*_{pos})`. Because `z_0` and `z_1` are independent uniform
  strings in `{0, 1}^b`, for every fixed `(h, pos, c)` the pair `(z_0, z_1 ⊕ e^*_{pos})` is uniform on `{0, 1}^{2b}`,
  independent of `i`. Symmetrically, Server 2 sees `q_2 = (z_0 ⊕ e^*_{pos}, z_1)`, which is uniform on `{0, 1}^{2b}`,
  independent of `i`. Thus statistical distance is `0` for every server and every pair of indices (`ε_p = 0`, perfect).

### 4. Circuits and exact gate counts

#### 4.1 Preprocessing: `G_P,j = 0` (`k = 1`), `G_P,j = (2^k − 3)·w` (`k ≥ 3`)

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

#### 4.2 Answer: `G_A,j = 0` (`k = 1`), `G_A,j = 2k − 4` (`k ≥ 3`)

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

#### 4.3 Query: `G_Q = 0` (`k = 1`), `G_Q = D_{oh}^-(k) + 2(k − 1)` (`k ≥ 3`)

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

#### 4.4 Reconstruction: `G_R(1) = 132,089`, `G_R(k) = 2k + 264,435` (`k ≥ 3`)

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

### 5. No-padding verification (`rules.md` §5) and local ODC audit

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

### 6. Native points and headline direct sum at `n = 10^{14}`

`costs.py` lists `P1, P3, P4, P5, P6` and nominates 5 direct sums at `k = 14` (`n = 10^{14}`):

| Candidate at `n = 10^{14}` | `W` | `S` (`S/n`) | `C` | `L` | `P` |
|---|---:|---:|---:|---:|---:|
| **`31,140,385·P5 + 342,544,246·P4` (Headline, `S ≤ 2n`)** | **`24,491,352,996,510`** | **`200,000,000,000,000`** (`2.000n`) | `24,489,795,977,230` | `98,819,468,210,479` | `375,510,204,022,784` |
| `457,763,671·P3 + 152,587,894·P1` (`S ≤ 1.1n`) | `35,000,915,580,590` | `109,999,999,909,888` (`1.100n`) | `35,000,000,053,252` | `141,208,496,308,383` | `184,999,999,766,528` |
| `381,469,726·P3 + 381,469,729·P1` (`S ≤ 1.0n`) | `37,500,762,982,460` | `99,999,999,950,848` (`1.000n`) | `37,500,000,043,012` | `151,266,479,665,621` | `162,499,999,858,688` |
| `179,515,165·P4 + 269,272,749·P3` (`S ≤ 1.5n`) | `29,413,021,338,062` | `149,999,999,975,424` (`1.500n`) | `29,411,764,731,914` | `118,679,630,160,362` | `270,588,235,218,944` |
| `155,701,928·P5 + 186,842,317·P4` (`S ≤ 2.5n`) | `22,450,661,221,156` | `249,999,999,729,664` (`2.500n`) | `22,448,979,640,334` | `90,584,766,817,403` | `477,551,019,819,008` |

### 7. Relation to published work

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

---

## Part B. Complete self-contained proof of Theorem B (`antipodal-drop-p0-4KiB`, odd `D ≥ 5`, `m = 2D − 1`)

## Antipodal-folded Euler coordinate-drop (`DROP-p0`) finite-difference two-server PIR with 4 KiB records

> Written against `rules.md` revision 6.4, sections 2 to 8. For any odd degree `D ≥ 5` with `m = 2D − 1` variables
> (`r = (D − 1) / 2 ≥ 2`, `m = 4r + 1`), we combine **antipodal evaluation-table folding** (halving per-server
> storage to `S = w·2^{m − 1}` with zero unused blocks and zero extra preprocessing gates `G_P = w·Z(m, D)`) with
> **capped mod-2 Euler coordinate-drop (`DROP-p0`)**, reducing per-server block reads and answer size from
> `V(m, r)` to `V(m − 1, r)` while keeping all `V(m − 1, r)` folded read addresses strictly pairwise distinct.
> At `n = 10^{14}` within the `S ≤ 4n` storage budget, the nominated direct sum `2·m33D17 + 10·m29D15` achieves
> **`W = 1,536,770,902,660`** (`1.537T`, `S = 3.6944n ≤ 4n`), cutting server work `W` by **32.54×** vs. Half-DB
> (`50.00T`) and by **23.02%** vs. plain antipodal FD (`1.996T`), while reducing communication `C` and client work
> `L` by the same **23.02%**. Every cost below is exact for the explicit circuits described; `costs.py` evaluates
> the cost theorem (§5) and lists the 10 native points and 5 Pareto-optimal direct sums (§6).

Notation. `w = 32768 = 2^{15}` (one 4 KiB block). `C(a, b)` is a binomial coefficient, zero when `b < 0` or `b > a`.
`V(m, r) = Σ_{s=0}^{r} C(m, s)`. `[m] = {0, …, m − 1}`. For `U ⊆ [m]`, `1_U ∈ {0, 1}^m` is its indicator vector,
`supp(y) = {p ∈ [m] : y_p = 1}`, `|y| = |supp(y)|`, `~y = y ⊕ 1^m`, and `int(u) = Σ_{p=0}^{m − 2} u_p 2^p`.
All bit arithmetic is over F₂; `⊕` is XOR.

### 0. The theorem

**Theorem.** Let `D ≥ 5` be an odd integer, and put `m = 2D − 1`, `r = (D − 1) / 2 ≥ 2` (so `m = 4r + 1 ≥ 9`),
`D' = D − 1 = 2r ≥ 4`, `p_0^{cap} = m − r − 1 = 3r`, `v_{p_0}^{last} = m − r − 3 = 3r − 2`, and `B = V(m − 1, r)`.
There is a two-server PIR scheme for databases of `n0 = w·C(m, D) = w·C(m, D')` bits, with perfect correctness and
perfect one-server privacy, whose circuits have, for each server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `w·2^{m − 1}` |
| `R_j` (read nodes) | `V(m − 1, r)` |
| `B_j` (distinct blocks read) | `V(m − 1, r)` |
| `U_j` (distinct stored bits used) | `w·V(m − 1, r)` |
| `G_A,j` (answer gates) | `54` if `r = 2`, else `32·r − 5` |
| `G_P,j` (preprocessing gates) | `w·Z(m, D)` |
| `C_q,j`, `C_a,j` (message lengths) | `m`, `w·V(m − 1, r)` |

and, for the client,

    G_Q = U(m, D − 1) + m,
    G_R = G_beta(m, D) + w·(4·V(m − 1, r) − 1) + 3·(w − 1),

where

    Z(m, D) = Σ_{p=0}^{m − 1} Σ_{t=1}^{min(D, m − p)} C(m − p − 1, t − 1) · (2^p − V(p, D − t)),

`U(m, D − 1)` is the exact gate count of the coin-free complement-unranking circuit `build_unrank_circuit(m, D − 1)`
of §4.3 (a procedure-defined count computed deterministically by `costs.py`, exhaustively verified on 100% of all
valid inputs across every branch-covering small case `D ∈ {5, 7, 9, 11}`), and `G_beta(m, D)` is the exact gate
count of the joint two-server scalar reconstruction-coefficient circuit of §4.4:

    G_beta(m, D) = G_beta^{drop}(m, D) + 2·(14·r^2 − 2·r) + 2·g_{gecnt}(m, D)
                   + 2·g_{comb}(m, D) + new_par_0(m, D) + new_par_1(m, D),

with

    G_beta^{drop}(m, D) = shared(m, D) + 2·(4·p_0^{cap} + 3·v_{p_0}^{last} + body_common(m, D))
                          + 2·parq_0(m, D) − parq_{skip}(m, D) − (2^r − 1 − r) − (r + 1),
    shared(m, D)        = p_0^{cap} + (m − r + 1) + (2m − 2) + r,
    parq_0(m, D)        = Σ_{s=2}^{r} C(h_s, s),
    parq_{skip}(m, D)   = Σ_{s=2}^{r} C(h_s − p_0^{cap}, s),
    body_common(m, D)   = 4·(V(m − 1, r) − m) + (p_0^{cap} + m − 1)
                          + 2·(V(m − 1, r − 2) − 1) + 4·C(m − 1, r − 1) + 3·C(m − 1, r),
    g_{gecnt}(m, D)     = (C(m − 1, 2) − 1) + ([r ≥ 3]·(C(m − 2, 2) − 1))
                          + Σ_{s=3}^{r} (C(m − 1, s) − 1)·(2s − 2),
    g_{comb}(m, D)      = 1 + 3·(m − 1) + Σ_{s=2}^{r} C(m − 1, s)·(2s + 1),
    new_par_0(m, D)     = C(m − 1, 2) − C(h_2, 2),
    new_par_1(m, D)     = C(m − 1, 2) − (C(h_2, 2) − C(h_2 − p_0^{cap}, 2)),

where `h_s = m − r + s` for `2 ≤ s ≤ r − 2` and `h_s = m − 1` for `s ∈ {r − 1, r}` (so `h_2 = m − 1` for
`r ∈ {2, 3}` and `h_2 = m − r + 2` for `r ≥ 4`). Hence the native scored costs are

    W = w·V(m − 1, r) + G_A,      S = w·2^{m − 1},      C = m + w·V(m − 1, r),
    L = U(m, D − 1) + m + G_beta(m, D) + w·(4·V(m − 1, r) − 1) + 3·(w − 1),
    P = w·2^{m − 1} + w·Z(m, D),

with error bounds `ε_c = ε_p = 0` (perfect).

### 1. The scheme

**Index and complement subset.** The index `i ∈ [n0]` arrives as `⌈log₂ n0⌉` binary wires. Because `w = 2^{15}`,
its low 15 bits are the copy number `c = i mod w`, and its remaining `b = ⌈log₂ C(m, D')⌉` bits are the rank
`s = ⌊i / w⌋ ∈ [C(m, D')]` (both pure wiring). Let `S' ⊆ [m]` be the `s`-th `D'`-subset in colex order, and set
its complement `S = [m] \ S'`. Since `m = 2D − 1` and `D' = D − 1`, the map `S' ↦ [m] \ S'` is a bijection between
`D'`-subsets and `D`-subsets of `[m]`, with indicator `v = 1_S = ~v'` where `v' = 1_{S'}`.

**Polynomials.** Write the database as `w` copies. Copy `c ∈ [w]` has one coefficient `a^c_T = x_{w·rank([m] \ T) + c}`
for each `D`-subset `T ⊆ [m]`, defining the homogeneous degree-`D` multilinear polynomial

    f_c(y) = ⊕_{|T| = D} a^c_T · Π_{p ∈ T} y_p,    y ∈ {0, 1}^m.

Clearly `f_c(y) = 0` identically whenever `|y| < D`.

**Antipodal folding and stored structure (both servers identical).** Define the F₂-linear folding map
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

**Capped dropped coordinate `p_0(q)` and coordinate compression `σ_q`.** Given any `q ∈ {0, 1}^m`, put
`p_0^{cap} = m − r − 1 = 3r` and define

    p_0(q) = min {p ∈ {0, …, p_0^{cap}} : q_p = 1}   if (q_0, …, q_{p_0^{cap}}) ≠ 0,
    p_0(q) = p_0^{cap}                                otherwise.

Let `σ_q : [m − 1] → [m] \ {p_0(q)}` be the unique order-preserving bijection: `σ_q(k) = k` for `k < p_0(q)` and
`σ_q(k) = k + 1` for `k ≥ p_0(q)`. Because `p_0(q) ≤ 3r < 4r = m − 1`, we ALWAYS have `σ_q(k) = k + 1` for all
`k ∈ {p_0^{cap}, …, m − 2}`, and in particular `σ_q(m − 2) = m − 1` unconditionally.

**Query.** From rank `s`, the client computes `v' = 1_{S'} ∈ {0, 1}^m` (`|S'| = D − 1`), draws `z` uniformly from
`{0, 1}^m` (`m` uniform coins), sets `q_1 = z` (wiring), and computes `q_{2, p} = z_p ⊕ (1 − v'_p) = XNOR(z_p, v'_p)`
for each `p ∈ [m]`, so `q_2 = z ⊕ 1_S`. The client sends `q_1` to server 1, sends `q_2` to server 2, and retains
`(q_1, v', q_2, c)` in its state (zero extra gates).

**Answer.** Server `j` receives `q_j ∈ {0, 1}^m`. For every subset `E ⊆ [m − 1]` with `|E| ≤ r`, in canonical order
(by increasing size `s = 0, …, r`, then lexicographically), it computes the `(m − 1)`-bit folded address
`addr_j(E) = fold(q_j ⊕ 1_{σ_{q_j}(E)})`, reads block `int(addr_j(E))`, and forwards the `w`-bit block
`a_{j, E} = T[addr_j(E)]`. The answer is these `B = V(m − 1, r)` blocks in order (`w·V(m − 1, r)` bits).

**Reconstruction.** From `(q_1, v', q_2)`, the client computes binary scalar coefficients

    β̃_j(E) = β_j^{drop}(E) ∧ 1[|q_j ⊕ 1_{σ_{q_j}(E)}| ≥ D]    for j ∈ {1, 2}, E ⊆ [m − 1], |E| ≤ r,

where `β_j^{drop}(E)` is the exact Euler coordinate-drop coefficient of Lemma 5 below, accumulates bitwise over all
`w` record positions

    acc = ⊕_{E ⊆ [m − 1], |E| ≤ r} ( (β̃_1(E) ∧ a_{1, E}) ⊕ (β̃_2(E) ∧ a_{2, E}) ),

and outputs bit `c` of `acc` via the reference multiplexer tree `M(w, 1)`.

### 2. Correctness

Fix any database `x`, any index `i` (so `c`, `S'`, and `S = [m] \ S'` with `|S| = D = 2r + 1`), and any coins
`z ∈ {0, 1}^m`. Drop the copy index `c` and write `f = f_c`.

**Lemma 1 (Finite-difference identity).** `⊕_{U ⊆ S} f(z ⊕ 1_U) = a_S`.

*Proof.* By linearity over F₂ it suffices to check a single monomial `g_T(y) = Π_{p ∈ T} y_p` with `|T| = D`. If
some `p ∈ S \ T`, pairing `U` with `U △ {p}` cancels all terms. Otherwise `S ⊆ T`, hence `T = S` (since
`|S| = |T| = D`), and the sum factors as `Π_{p ∈ S} ((z_p ⊕ 0) ⊕ (z_p ⊕ 1)) = 1`. ∎

**Lemma 2 (Half-ball split).** Letting `q_1 = z` and `q_2 = z ⊕ 1_S`,

    a_S = Σ_1 ⊕ Σ_2,    where    Σ_j = ⊕_{F ⊆ S, |F| ≤ r} f(q_j ⊕ 1_F).

*Proof.* Because `|S| = D = 2r + 1` is odd, every subset `U ⊆ S` has either `|U| ≤ r` (`U = F`, `z ⊕ 1_U = q_1 ⊕ 1_F`)
or `|S \ U| ≤ r` (`U = S \ F`, `z ⊕ 1_U = q_2 ⊕ 1_F`), and never both. ∎

**Lemma 3 (Homogeneous-degree Euler identity over F₂).** For every `y' ∈ {0, 1}^m`,

    ⊕_{p ∈ supp(y')} f(y' ⊕ e_p) = (|y'| + 1) · f(y')   (mod 2).

*Proof.* By linearity over F₂, consider one monomial `g_T(y) = Π_{p ∈ T} y_p` with `|T| = D`. If `T ⊈ supp(y')`,
then `T ⊈ supp(y' ⊕ e_p)` for all `p ∈ supp(y')`, so both sides are `0`. If `T ⊆ supp(y')`, then `g_T(y') = 1`,
and `g_T(y' ⊕ e_p) = 1` iff `p ∈ supp(y') \ T`. There are `|y'| − D` such coordinates, and since `D` is odd,
`|y'| − D ≡ |y'| + 1 (mod 2)`. ∎

**Lemma 4 (Coordinate elimination and capped boundary vanishing at `m = 4r + 1`).** Fix `j ∈ {1, 2}`, write
`q = q_j`, `p_0 = p_0(q)`, `S_j^* = σ_q^{-1}(S \ {p_0})`, and `Q_j^* = σ_q^{-1}(supp(q) \ {p_0})`.
1. If `(q_0, …, q_{p_0^{cap}}) = 0`, then at most `m − 1 − p_0^{cap} = r` bits of `q` are `1`, so `|q| ≤ r` and
   `|q ⊕ 1_F| ≤ 2r < D`, `|q ⊕ 1_{σ_q(E)}| ≤ 2r < D` for all `|F|, |E| ≤ r`; hence `Σ_j = 0` and
   `f(q ⊕ 1_{σ_q(E)}) = 0` identically for every database.
2. If `q_{p_0} = 1` and `p_0 ≥ m − r − 2 = 3r − 1`, then for every `F ⊆ [m]` with `p_0 ∈ F` and `|F| ≤ r`, bit
   `p_0` of `q ⊕ 1_F` is `0`, at most `m − 1 − p_0 ≤ r + 1` coordinates `> p_0` are `1`, and at most
   `|F \ {p_0}| ≤ r − 1` coordinates `< p_0` are `1` (since `q_p = 0` for all `p < p_0`); hence
   `|q ⊕ 1_F| ≤ (r + 1) + (r − 1) = 2r < D`, so `f(q ⊕ 1_F) = 0` identically for every database.
3. For every `q` with `q_{p_0} = 1` and every `F ⊆ S` with `p_0 ∈ F` and `|F| ≤ r`, setting `F' = F \ {p_0}` and
   `y' = q ⊕ 1_{F'}` gives `p_0 ∈ supp(y')` and `q ⊕ 1_F = y' ⊕ e_{p_0}`, so Lemma 3 yields

       f(q ⊕ 1_F) = (|y'| + 1) · f(y') ⊕ ⊕_{p ∈ supp(y') \ {p_0}} f(y' ⊕ e_p),

   in which every term has the form `f(q ⊕ 1_{σ_q(E)})` with `E ⊆ [m − 1]` and `|E| ≤ r`.

*Proof.* Immediate from `D = 2r + 1`, `m = 4r + 1`, `p_0^{cap} = 3r`, `f(y) = 0` for `|y| < D`, and Lemma 3. In (2),
since the Euler RHS of (3) equals `f(q ⊕ 1_F) = 0` identically for every database, replacing `v_{p_0}` with any bit
`ṽ_{p_0} ∈ {0, 1}` when `p_0 ≥ 3r − 1` adds `0` identically to `Σ_j`. ∎

**Lemma 5 (Exact closed-form `DROP-p0` coefficients `β_j^{drop}(E)` and folded coefficients `β̃_j(E)`).**
Put `v_{p_0}^{last} = m − r − 3 = 3r − 2 ≥ 4` (for all `r ≥ 2`), and define
`ṽ_{p_0, j} = (q_{j, 0} ∧ ¬v'_0) ∨ ⋁_{p=1}^{v_{p_0}^{last} − 1} ((q_{j, p} ∧ ¬seen_{j, p−1}) ∧ ¬v'_p) ∨ (¬seen_{j, v_{p_0}^{last} − 1} ∧ ¬v'_{v_{p_0}^{last}})`,
which satisfies `ṽ_{p_0, j} = 1 − v'_{p_0(q_j)} = v_{p_0(q_j)}` whenever `p_0(q_j) ≤ v_{p_0}^{last} = 3r − 2`.
For each `j ∈ {1, 2}` and `E ⊆ [m − 1]` (`|E| ≤ r`), define:
- `allS_j(E) = [E ⊆ S_j^*]`,
- `u_{1, j}(E) = ṽ_{p_0, j} ∧ [|E \ S_j^*| = 1 \text{ and the unique } k^* ∈ E \ S_j^* \text{ lies in } Q_j^*]`,
- `parQ_j(E) = |E ∩ Q_j^*| mod 2`,
- `g_{par} = (¬v'_0) ⊕ ⊕_{p=1}^{m − 1} (q_{1, p} ∨ ¬v'_p)`, and `g_{bit, j} = (¬ṽ_{p_0, j}) ∨ g_{par}`.

Define `β_j^{drop}(E)` (for all `r ≥ 2`) by:
- `β_j^{drop}(∅) = g_{bit, j}`,
- for `1 ≤ |E| ≤ r − 2`: `β_j^{drop}(E) = (allS_j(E) ∧ g_{bit, j}) ∨ u_{1, j}(E)`,
- for `|E| = r − 1`: `β_j^{drop}(E) = (allS_j(E) ∧ ((¬ṽ_{p_0, j}) ∨ (|q_j| ⊕ (r − 1) ⊕ parQ_j(E)))) ∨ u_{1, j}(E)`,
- for `|E| = r`: `β_j^{drop}(E) = (allS_j(E) ∧ ¬(ṽ_{p_0, j} ∧ parQ_j(E))) ∨ u_{1, j}(E)`.

Finally set `β̃_j(E) = β_j^{drop}(E) ∧ 1[|q_j ⊕ 1_{σ_{q_j}(E)}| ≥ D]`. Then for every database, every `S` (`|S| = D`),
and every `z ∈ {0, 1}^m`,

    ⊕_{E ⊆ [m − 1], |E| ≤ r} β̃_j(E) ∧ T[fold(q_j ⊕ 1_{σ_{q_j}(E)})] = Σ_j.

*Proof.* By the exact antipodal identity `(★)` in §1,
`1[|q_j ⊕ 1_{σ_{q_j}(E)}| ≥ D] · T[fold(q_j ⊕ 1_{σ_{q_j}(E)})] = f(q_j ⊕ 1_{σ_{q_j}(E)})` identically for every
`E ⊆ [m − 1]`. Hence the LHS equals `⊕_{|E| ≤ r} β_j^{drop}(E) · f(q_j ⊕ 1_{σ_{q_j}(E)})`.

By Lemma 4(1), if `(q_{j, 0}, …, q_{j, p_0^{cap}}) = 0`, both sides equal `0`. Assume now `q_{j, p_0} = 1`. By
Lemma 4(2)–(3), expanding every `F ⊆ S` with `p_0 ∈ F` (`|F| ≤ r`) via Euler and scaling by `ṽ_{p_0, j}` preserves
`Σ_j` identically. Write `q = q_j`, `S^* = S_j^*`, `Q^* = Q_j^*`, `ṽ = ṽ_{p_0, j}`. If `ṽ = 0`, only direct terms
remain, giving `β_j^{drop}(E) = allS_j(E)`, matching every formula above (since `u_{1, j}(E) = 0` and all multiplier
bits equal `1`). When `ṽ = 1`, each `E ⊆ [m − 1]` (`|E| ≤ r`) receives mod-2 contributions from:
(i) direct term: `1` iff `E ⊆ S^*`;
(ii) diagonal Euler term `F' = E`: `(|q| + |E| + 1) mod 2` iff `E ⊆ S^*` and `|E| ≤ r − 1`;
(iii) off-diagonal Euler terms `F' = E \ {k}` (`k ∈ E`): `1` for each `k ∈ E ∩ Q^*` with `E \ {k} ⊆ S^*`;
(iv) off-diagonal Euler terms `F' = E ∪ {k}` (`k ∉ E`): `1` for each `k ∈ S^* \ (E ∪ Q^*)` when `|E| ≤ r − 2`.
- If `|E \ S^*| ≥ 2`, all four vanish and `allS_j(E) = u_{1, j}(E) = 0`.
- If `|E \ S^*| = 1` with `E \ S^* = {k^*}`, only (iii) at `k = k^*` fires, giving `[k^* ∈ Q^*] = u_{1, j}(E)`
  (disjoint from `allS_j(E) = 0`, so XOR equals OR).
- If `E ⊆ S^*` (`allS_j(E) = 1`, `u_{1, j}(E) = 0`):
  - `|E| = r`: (i) + (iii) = `1 ⊕ parQ_j(E) = ¬parQ_j(E)`.
  - `|E| = r − 1`: (i) + (ii) + (iii) = `1 + (|q| + (r − 1) + 1) + parQ_j(E) ≡ |q| + (r − 1) + parQ_j(E) (mod 2)`.
  - `|E| ≤ r − 2`: (i) + (ii) + (iii) + (iv) =
    `1 + (|q| + |E| + 1) + |E ∩ Q^*| + (|S^* \ Q^*| − (|E| − |E ∩ Q^*|)) ≡ |q| + |S^* \ Q^*| = |supp(q) ∪ S| (mod 2)`
    (using `q_{p_0} = 1 ⇒ S^* \ Q^* = S \ supp(q)`). Since `supp(q_2) ∪ S = (supp(q_1) △ S) ∪ S = supp(q_1) ∪ S`,
    `|supp(q_j) ∪ S| mod 2` is identical for both servers. At coordinate `0`, `(q_{1, 0}, v_0) = (1, 0)` implies
    `q_{2, 0} = 1`, hence `p_0(q_1) = p_0(q_2) = 0` and `ṽ_{p_0, 1} = ṽ_{p_0, 2} = 0` (so `g_{par}` is unused on
    both servers); on all inputs where either `ṽ_{p_0, j} = 1`, `q_{1, 0} ∨ v_0 = v_0 = ¬v'_0`. Hence
    `g_{par} = (¬v'_0) ⊕ ⊕_{p=1}^{m − 1} (q_{1, p} ∨ ¬v'_p)` equals `|supp(q_j) ∪ S| mod 2` whenever `ṽ_{p_0, j} = 1`. ∎

**Lemma 6 (Compressed-coordinate weight-threshold identity).** Fix `j ∈ {1, 2}` and write `q = q_j`, `p_0 = p_0(q)`.
Define `q'_{j, k} = seen_{j, k} ∧ q_{j, k + 1}` for `0 ≤ k < p_0^{cap}` and `q'_{j, k} = q_{j, k + 1}` for
`p_0^{cap} ≤ k ≤ m − 2`. Then for EVERY `q ∈ {0, 1}^m` (including `(q_0, …, q_{p_0^{cap}}) = 0`) and EVERY
`k ∈ [m − 1]`, `q'_{j, k} = q_{σ_q(k)}`. Consequently, for every `E ⊆ [m − 1]` of size `s = |E| ≤ r`, writing
`c_E = Σ_{k ∈ E} q'_{j, k} ∈ {0, …, s}` and `ge_j[t] = 1[|q_j| ≥ t]`:

1. `|q_j ⊕ 1_{σ_q(E)}| ≥ D  ⟺  |q_j| ≥ D − s + 2·c_E`, with all thresholds `D − s + 2·c_E ∈ [r + 1, 3r + 1]`.
2. Letting `ge_cnt_j(E, k) = 1[c_E ≥ k]` (`1 ≤ k ≤ s`),

       1[|q_j ⊕ 1_{σ_q(E)}| ≥ D] = ge_j[D + s] ∨ ⋁_{k=0}^{s − 1} ( (¬ge_cnt_j(E, k + 1)) ∧ ge_j[D − s + 2k] ).

3. For `s = 2`, `E = {a, b}`, writing `par_{a, b} = q'_{j, a} ⊕ q'_{j, b}`,

       1[|q_j ⊕ 1_{σ_q(E)}| ≥ D] = (ge_j[D + 2] ∨ (par_{a, b} ∧ ge_j[D])) ∨ ((¬ge_cnt_j(E, 1)) ∧ ge_j[D − 2]).

4. For every prefix subset `E = {0, 1, …, s − 1}` (`2 ≤ s ≤ r`) and every `k ∈ {1, …, s}`,

       ge_cnt_j({0, …, s − 1}, k) = 1[|q_{j, 0..s}| ≥ k + 1].

*Proof.* For `k < p_0`, `q_k = 0` and `seen_{j, k} = 0`, so `q'_{j, k} = 0 = q_k = q_{σ_q(k)}`; for
`p_0 ≤ k < p_0^{cap}`, `seen_{j, k} = 1` (if `q_{p_0} = 1`; if `q_{p_0} = 0`, then `p_0 = p_0^{cap}` so the range is
empty), giving `q'_{j, k} = q_{k + 1} = q_{σ_q(k)}`; for `k ≥ p_0^{cap}`, `σ_q(k) = k + 1` and `q'_{j, k} = q_{k + 1}`.
Thus `q'_{j, k} = q_{σ_q(k)}` identically. Flipping `σ_q(E)` turns `c_E` ones into zeros and `s − c_E` zeros into
ones, so `|q ⊕ 1_{σ_q(E)}| = |q| + s − 2·c_E`, proving (1). Since `ge_j[t]` is non-increasing in `t`,
`¬ge_cnt_j(E, k + 1) = 1[c_E ≤ k]` activates `ge_j[D − s + 2k]` for all `k ∈ {c_E, …, s − 1}`, whose OR with
`ge_j[D + s]` equals the maximum value `ge_j[D − s + 2·c_E]`, proving (2). Checking `c_E ∈ {0, 1, 2}` directly
verifies (3): `c_E = 0 ⇒ ge_j[D − 2]`, `c_E = 1 ⇒ ge_j[D]`, `c_E = 2 ⇒ ge_j[D + 2]`. For (4), `E = {0, …, s − 1}`
lies inside `{0, …, p_0^{cap} − 1}` (since `s ≤ r < 3r`); if `q_{0..s} = 0^{s+1}`, then `c_E = 0` and
`|q_{0..s}| = 0 < k + 1`; otherwise `q'_{j, k} = 0` for `k < p_0` and `q'_{j, k} = q_{k + 1}` for
`p_0 ≤ k ≤ s − 1`, so `c_E = |q_{0..s}| − 1`, whence `c_E ≥ k ⟺ |q_{0..s}| ≥ k + 1`. ∎

Combining Lemmas 1, 2, 5, and 6 across all `w` copies and selecting bit `c` yields `a^c_S = x_i` identically for
every database, index, and coin string (`ε_c = 0`, perfect).

### 3. Privacy

Server 1 receives `q_1 = z`, uniform on `{0, 1}^m` independent of `i`. Server 2 receives `q_2 = z ⊕ 1_S`; for every
fixed `S`, `z ↦ z ⊕ 1_S` is a bijection on `{0, 1}^m`, so `q_2` is also uniform on `{0, 1}^m` independent of `i`.
Statistical distance is `0` for every pair of indices (`ε_p = 0`, perfect).

### 4. Circuits and exact gate counts

#### 4.1 Preprocessing: `G_P,j = w·Z(m, D)`

Each copy `c ∈ [w]` is preprocessed independently by the sparse `m`-layer subset zeta transform from the degree-`D`
layer over `{0, 1}^m` (emitting an XOR gate at `(p, y)` iff `y_p = 1`, `t = |y_{p..m − 1}| ∈ {1, …, min(D, m − p)}`,
and `|y_{0..p − 1}| ≥ D − t + 1`), then wiring `T[u]_c = state[y_hi(u)]` for each `u ∈ {0, 1}^{m − 1}`. No
`state[y]` with `|y| < D` is ever computed or stored, and all `w` copies are independent, yielding exact

    G_P,j = w · Z(m, D) = w · Σ_{p=0}^{m − 1} Σ_{t=1}^{min(D, m − p)} C(m − p − 1, t − 1)·(2^p − V(p, D − t)).

#### 4.2 Answer: `G_A,j = 54` (`r = 2`) or `32·r − 5` (`r ≥ 3`), `R_j = B_j = V(m − 1, r)`, `U_j = w·V(m − 1, r)`

Given `q = q_j ∈ {0, 1}^m`, put `p_0^{cap} = 3r`. For any `E ⊆ [m − 1]` (`|E| ≤ r`), let `y = q ⊕ 1_{σ_q(E)}` and
`e_{last} = 1[(m − 2) ∈ E]`. Because `p_0(q) ≤ 3r < 4r = m − 1`, `σ_q(m − 2) = m − 1` unconditionally and no other
element of `[m − 1]` maps to `m − 1`; thus `y_{m − 1} = q_{m − 1} ⊕ e_{last}`, and for every `p ∈ {0, …, m − 2}`,

    fold(y)_p = y_p ⊕ y_{m − 1} = (y_p ⊕ q_{m − 1}) ⊕ e_{last}.

Writing `in_cur = (p < p_0^{cap} ∧ p ∈ E)` and `in_prev = (p > 0 ∧ (p − 1) ∈ E)`:
- `(0, 0)`: `y_p = q_p`, so `y_p ⊕ q_{m − 1} = q_p ⊕ q_{m − 1} =: u_{0, p}` (and `¬u_{0, p}` when `e_{last} = 1`).
- `(1, 0)` (`p < p_0^{cap}`):
  - At `p = 0`: `y_0 = 1` unconditionally (flips `0 → 1` if `q_0 = 0`; unchanged `1` if `q_0 = 1`), so
    `y_0 ⊕ q_{m − 1} = ¬q_{m − 1}` (and `q_{m − 1}` when `e_{last} = 1`).
  - At `1 ≤ p < p_0^{cap}`: `y_p = 1` if `p ≤ p_0(q)` and `y_p = q_p` if `p > p_0(q)`. Since `seen_p = 0` for
    `p < p_0(q)` (where `q_p = 0`) and `seen_p = 1` for `p ≥ p_0(q)` (where `q_{p_0} = 1`), we have the exact
    identity `y_p = q_p ⊕ (¬seen_p)`, hence `y_p ⊕ q_{m − 1} = XNOR(u_{0, p}, seen_p) =: b10_p` (and
    `¬b10_p =: nb10_p`, an explicit NOT gate directly feeding read addresses when `e_{last} = 1`).
- `(0, 1)` (`p ≥ 1`):
  - At `1 ≤ p ≤ p_0^{cap}`: `y_p = q_p ⊕ seen_{p − 1}`, so `y_p ⊕ q_{m − 1} = XOR(u_{0, p}, seen_{p − 1}) =: b01_p`
    (and `¬b01_p =: nb01_p`, an explicit NOT gate directly feeding read addresses when `e_{last} = 1`).
  - At `p_0^{cap} + 1 ≤ p ≤ m − 2`: `p > p_0(q)` unconditionally, so `y_p = ¬q_p` and `y_p ⊕ q_{m − 1} = ¬u_{0, p}`
    (and `u_{0, p}` when `e_{last} = 1`).
- `(1, 1)` (`1 ≤ p < p_0^{cap}`, reachable for all `r ≥ 2` via `{p − 1, p}`): `y_p = ¬(q_p ∧ seen_{p − 1}) =: nand_p`,
  so `y_p ⊕ q_{m − 1} = XOR(q_{m − 1}, nand_p) =: b11_p` (and `¬b11_p =: nb11_p`, an explicit NOT gate directly
  feeding read addresses when `e_{last} = 1`). Because `p < 3r < 4r − 1 = m − 2`, `{p − 1, p, m − 2}` has size `3`,
  so `nb11_p` is reached iff `r ≥ 3`!

**Exact gate count (`G_A,j`):**
- `u_{0, p}` (`0 ≤ p ≤ m − 2`): `4r` XOR gates.
- `¬u_{0, p}` (`0 ≤ p ≤ m − 2`): `4r` NOT gates (each feeds primary read-address outputs directly, e.g., `E = {m − 2}`).
- `seen_p` (`1 ≤ p ≤ p_0^{cap} − 1`): `3r − 1` OR gates.
- `¬q_{m − 1}`: `1` NOT gate (feeds bit `0` of `addr({0})`).
- `b10_p` (XNOR) and `nb10_p = ¬b10_p` (NOT feeding read addresses directly, `1 ≤ p ≤ p_0^{cap} − 1`): `2·(3r − 1)` gates.
- `b01_p` (XOR) and `nb01_p = ¬b01_p` (NOT feeding read addresses directly, `1 ≤ p ≤ p_0^{cap}`): `2·(3r)` gates.
- `nand_p, b11_p` (`1 ≤ p ≤ p_0^{cap} − 1`): `2·(3r − 1)` gates.
- `nb11_p = ¬b11_p` (NOT feeding read addresses directly, `1 ≤ p ≤ p_0^{cap} − 1`): `3r − 1` gates if `r ≥ 3`, else `0` gates.

Every complementary address polarity (`¬u_{0, p}`, `¬q_{m − 1}`, `nb10_p`, `nb01_p`, `nb11_p`) is formed by an
explicit standalone NOT gate whose output directly feeds primary read-address wires (falling directly under the
`rules.md` §5 kind-3 read-address NOT exemption, with zero complementary pairs of binary gates). All remaining gate
input wire pairs and truth tables are disjoint across gate families, summing to:
- For `r = 2`: `4r + 4r + (3r − 1) + 1 + 2·(3r − 1) + 2·(3r) + 2·(3r − 1) = 29r − 4 = 54` gates.
- For `r ≥ 3`: `(29r − 4) + (3r − 1) = 32·r − 5` gates.

**Pairwise distinctness (`B_j = R_j = V(m − 1, r)`, `U_j = w·V(m − 1, r)`):** For any `E_1, E_2 ⊆ [m − 1]` with
`|E_1|, |E_2| ≤ r`, `fold(q ⊕ 1_{σ_q(E_1)}) = fold(q ⊕ 1_{σ_q(E_2)}) ⟺ σ_q(E_1) △ σ_q(E_2) ∈ {∅, [m]}`. Because
`p_0(q) ∉ σ_q(E_1) ∪ σ_q(E_2)` (and also `|σ_q(E_1) △ σ_q(E_2)| ≤ 2r < m`), `σ_q(E_1) △ σ_q(E_2) ≠ [m]`, so
`addr_j(E_1) = addr_j(E_2) ⟺ E_1 = E_2`. Every block `u ∈ {0, 1}^{m − 1}` is read at `E = ∅` on query `q = u‖0`,
so zero stored bits are unused.

#### 4.3 Query: `G_Q = U(m, D − 1) + m` (coin-free procedure-defined `U(m, D − 1)`)

The query circuit `build_query(m, D)` decomposes cleanly into two disjoint stages:
1. **Coin-free complement unranking `build_unrank_circuit(m, D')` (`D' = D − 1`, exact procedure-defined count
   `U(m, D − 1)` gates):** takes ONLY the rank `s` (`b = ⌈log₂ C(m, D')⌉` wires, **zero coins**) and computes the
   non-negated indicator wires `v' = 1_{S'} ∈ {0, 1}^m` (`|S'| = D'`).
2. **Coin masking (`m` gates, exact closed-form):** takes `z_0, …, z_{m − 1}` (`m` uniform coins) and computes
   `q_{2, p} = XNOR(z_p, v'_p)` for each `p ∈ [m]` (or `XOR(z_p, u)` if `v'_p` were negated). Because each coin
   wire `z_p` enters ONLY gate `q_{2, p}`, these `m` gates are strictly disjoint from `build_unrank_circuit(m, D − 1)`
   and from each other, and `q_1 = z` is pure wiring, giving exact

       G_Q = U(m, D − 1) + m.

**Uniform structural colex unranking `build_unrank(c, s, m, D')` (for all `m, D'` with `D' ≥ 1`, `m − D' ≥ 5`).**
In our scheme `m = 2D − 1` and `D' = D − 1`, so `m − D' = D ≥ 5 > 4` (no Rule 5b stay-folding exception ever
applies). Keep physical state flags `τ_1, …, τ_{D'}` only for non-zero remaining counts `t ∈ {1, …, D'}` (initially
`τ_{D'} = 1`; the absorbing done state `t = 0` emits no gate and is tracked only at compile time) and a residual bus
`s` on `b = ⌈log₂ C(m, D')⌉` wires. All internal wires are tracked as signed literals `(wire, polarity)` so every
internal negation is absorbed into the 4-bit truth table of its consuming two-input gate, while every final output
`v'_p` is emitted non-negated (`allow_neg_out = False` on the final OR). At compile time the builder maintains, for
each reachable *true* remaining count `t* ∈ {0, 1, …, D'}`:
- a union `I_{t*}` of closed integer intervals (merged via `merge_iv_c`, collapsing to the enclosing hull
  `[(res[0][0], res[-1][1])]` whenever `len(res) > IV_CAP = 8`, i.e., at least nine disjoint merged intervals;
  block splits via `split_blocks_c` over `width`-bit blocks collapse soundly to the enclosing block hull
  `[(k << width, ((ke + 1) << width) − 1)]` whenever `ke − k > BLOCK_CAP = 4`, i.e., at least six blocks),
- a set `P_{t*}` of bit indices `j` where a Rule-4b shift `+2^j` may currently be pending.

At each step `p = m − 1` down to `0`, the builder executes five uniform structural rules:
- **Per-step bus trim.** Truncate `s` to `b_p = ⌈log₂ max_{t ∈ T} C(p + 1, t)⌉` wires (`0` if the maximum is `1`),
  and replace each `I_{t*}` (`t* ∈ {0} ∪ T`) by `I_{t*} mod 2^{b_p}`.
- **Per-state comparison and Rule 3 (cap-prefix carry folding).** For each active `t ∈ T` (`t ≥ 1`):
  - If `C(p, t) = 0` (`p < t`), set `ι_t = τ_t`.
  - If `C(p, t) ≥ C(p + 1, t)`, element `p` is never taken at state `t`.
  - Otherwise let `w_t = min(b_p, ⌈log₂ C(p + 1, t)⌉)` and `r_t = ⌈log₂ C(p, t − 1)⌉` (`0` if `C(p, t − 1) ≤ 1`),
    and form the ripple carry chain of `s[:w_t] + (2^{w_t + 1} − C(p, t))`: `c_0 = 0`, `c_{j+1} = s_j ∨ c_j` if
    `k_j = 1` else `s_j ∧ c_j`, where `k_j` is bit `j` of `2^{w_t + 1} − C(p, t)`.
    - *Rule 3:* For `j ≥ r_t`, `c_{j+1}` feeds only `c_{w_t}`. Whenever `j ≥ r_t`, `P_t = ∅`, `k_j = 1`, bit
      `j` of `C(p, t)` is `0`, and `(C(p, t) & ¬(2^{j+1} − 1)) | 2^j ≥ C(p + 1, t)`, omit the OR gate (`c_{j+1} = c_j`)
      and set bit `j` in `M_skip`.
- **Rule 5 (sound guard omission).**
  - Set `ι_t = c_{w_t}` (omitting `τ_t`) iff for every other reachable true state `t' ∈ dom(I) \ {t}` (explicitly
    including `t' = 0` whenever `0 ∈ dom(I)`), either:
    (a) `max_{x ∈ I_{t'} mod 2^{w_t}} (x & ¬M_skip) < C(p, t)`, or
    (b) `t = 1`, `t' ≥ 1`, and either `C(p, t') = 0` or (`C(p, t') ≤ C(p, 1)` and `w_{t'} ≥ w_1`).
    Otherwise set `ι_t = τ_t ∧ c_{w_t}`.
  - Set `v'_p = ∨_{t ∈ T} ι_t` (with `allow_neg_out = False` on the final OR), and update each `t ∈ {1, …, D'}`
    reachable at `p − 1` by `τ'_t = (τ_t ∧ ¬ι_t) ∨ ι_{t+1}` (with `allow_neg_out = False` at `p = 1, t = 1` so `v'_0`
    is non-negated).
- **Rules 1, 2, and 4 (carry-delta residual update).** Truncate `s` to `b_{p − 1} = ⌈log₂ max_{t ∈ T'} C(p, t)⌉`.
  - *Rule 1 (skip `t = 1`):* State `t = 1` transitions to `t* = 0`, which never reads `s` again; emit zero
    residual-update gates for `t = 1`.
  - *Rule 2 (no high-bit clearing):* For each `t ≥ 2` with a comparison above, update only bits
    `j < min(b_{p − 1}, w_t, r_t)`.
  - *Rule 4 (multi-step carry-delta / MSB observability folding):* Normally bit `j < r_t` updates as
    `s_j ← s_j ⊕ (ι_t ∧ (c_j ⊕ k_j))`. Rule 4b is eligible at `(p, t, j)` only when every `j_1 ∈ P_t` satisfies
    either `(j_1 ≥ r_t ∧ j < j_1)` or `(j_1 = j ∧ k_j = 1)`. When eligible, `c_j ≠ 0`, and `low = C(p, t) mod 2^j > 0`,
    let `s_min = (C(p, t) & ¬(2^j − 1)) + 2^j`. (For `j ≤ r_t − 2`, `s_min + 2^j < C(p, t) + 2^{r_t − 1} < C(p + 1, t)`,
    so ONLY `j = r_t − 1` can satisfy `s_min + 2^j ≥ C(p + 1, t)`, structurally enforcing `|P_t| ≤ 1`.) When
    `s_min + 2^j ≥ C(p + 1, t)`, `c_j = 0` occurs on `[C(p, t), C(p + 1, t))` only on
    `[s_min, min(C(p + 1, t) − 1, s_min + low − 1)]`, whose residual `y = s − C(p, t)` lies in `[y_min, y_max]`.
    Require `y_max < 2^j` and verify the forced-take chain `(p − k, t − k)` for `k = 1, 2, …` (updating
    `y_min ← y_min − C(p − k, t − k)`, `y_max ← y_max − C(p − k, t − k)` after each step): if at every step
    `y_min ≥ C(p − k, t − k)` and `y_max < 2^j` until `t − k = 1` or `⌈log₂ C(p − k, t − k − 1)⌉ ≤ j`, replace
    `ι_t ∧ (c_j ⊕ k_j)` with `ι_t` when `k_j = 0` (`s_j ← s_j ⊕ ι_t`, 1 gate) and with `0` when `k_j = 1` (0 gates).

**Whole-range simulation invariant and proof of correctness for all odd `D ≥ 5` (`m = 2D − 1`, `D' = D − 1`).**
For any valid rank `s_0 ∈ [0, C(m, D'))`, let `S' ⊆ [m]` be the `s_0`-th `D'`-subset in colex order, and at the
start of step `p` let `(t*, r*)` be the exact mathematical greedy state (`t* = |S' ∩ {0, …, p}|`,
`r* = Σ_{u=1}^{t*} C(c_u, u) ∈ [0, C(p + 1, t*))`), and `s_bus = int(s[:b_p])`. By downward induction on
`p = m − 1, …, 0`, every valid input satisfies:
- **(I1):** For every `t ∈ T` (`t ∈ {1, …, D'}`), `τ_t = [t* = t]` strictly (all `τ_t = 0` when `t* = 0`).
- **(I2):** If `t* ≥ 1`, then `s_bus mod 2^{w_{t*}} = r* + δ`, where either `δ = 0`, or `δ = 2^j` with `j ∈ P_{t*}`,
  `j < w_{t*}`, and `(p, t*, r*, j)` satisfies the forced-take chain contract (`C(p − k, t* − k) ≤ r*_k < 2^j` until
  `t* − k = 1` or `r_{t* − k} ≤ j`).
- **(I3):** `t* ∈ dom(I)` and `s_bus ∈ I_{t*}` (indexed by the *true* state `t*`).

*Proof of induction.*
- *Base (`p = m − 1`):* `t* = D'`, `r* = s_0 ∈ [0, C(m, D'))`, `τ_{D'} = 1`, `s_bus = s_0 ∈ I_{D'}`, `δ = 0`,
  `P_{D'} = ∅`. Thus (I1)–(I3) hold.
- *Step `p` comparisons & guard omission:* When `t* ≥ 1`, `c_{w_{t*}} = [r* ≥ C(p, t*)]` (exact under Rule 3 since
  `r* < C(p + 1, t*)` forces `r*_j = 0` on skipped boundary prefixes; exact under `δ = 2^j` since Rule 3 is
  disabled and `C(p, t*) ≤ r* < 2^j`). For every active `t ≠ t*`, (I3) ensures `s_bus ∈ I_{t*}`:
  clause (a) forces `c_{w_t} = 0` so `ι_t = 0 = τ_t ∧ c_{w_t}`; clause (b) (`t = 1, t* ≥ 1`) fires `c_{w_1} = 1`
  only when `s_bus mod 2^{w_{t*}} ≥ s_bus mod 2^{w_1} ≥ C(p, 1) ≥ C(p, t*)`, so `ι_{t*} = 1` already sets `v'_p = 1`,
  while `t = 1` neither writes `s` (Rule 1) nor perturbs `stay_1 = τ_1 ∧ ¬ι_1 = 0` (since `τ_1 = 0` by (I1)).
  Thus `v'_p = [t* ≥ 1 ∧ r* ≥ C(p, t*)] = [p ∈ S']`, and `ι_t = [t* = t ∧ r* ≥ C(p, t)]` is exact for all `t ≥ 2`.
- *Preservation to `p − 1`:* Exactness of `ι_t` (`t ≥ 2`) and `τ_1 ∧ ¬ι_1 = [t* = 1 ∧ r* < C(p, 1)]` preserves (I1)
  strictly. Only `ι_{t*}` (`t* ≥ 2`) modifies `s`, preserving (I2) and the verified forced-take chain across Rule 4b. Every true transition (`t* = 0` staying or receiving `t* = 1` taking `p`; `t* = t` staying with
  `δ = 0, s_bus mod 2^{w_t} < C(p, t)`; `t* = t + 1` taking `p` on `[C(p, t + 1), hi_cap]`) is soundly over-approximated
  by `_sub_top` / `_shift_blk` (which subtracts `C(p, t + 1)` mod `2^{r_{t+1}}`, preserves unmodified high bits
  `≥ r_{t+1}`, and unions `+2^{sj}` for every `sj ∈ shifts_in`), followed by monotone hull merges `split_blocks_c` /
  `merge_iv_c` and mod `2^{b_{p − 1}}` reduction, preserving (I3). ∎

**Exact `U(m, D − 1)` and `G_Q = U(m, D − 1) + m` for all 10 listed native points:**

| `(m, D)` | `U(m, D − 1)` | `G_Q` | `(m, D)` | `U(m, D − 1)` | `G_Q` |
|---|---:|---:|---|---:|---:|
| `(9, 5)` | `171` | `180` | `(29, 15)` | `5,569` | `5,598` |
| `(13, 7)` | `487` | `500` | `(33, 17)` | `8,327` | `8,360` |
| `(17, 9)` | `1,119` | `1,136` | `(37, 19)` | `11,942` | `11,979` |
| `(21, 11)` | `2,140` | `2,161` | `(41, 21)` | `16,344` | `16,385` |
| `(25, 13)` | `3,597` | `3,622` | `(45, 23)` | `21,615` | `21,660` |

**Exhaustive §8.5 every-input verification and 100% branch/source-line coverage of `build_unrank_circuit(m, D')`:**
`costs.small_case_test()` exhaustively evaluates `build_unrank_circuit(m, D')` on **100% of all valid inputs**
(`s ∈ [0, C(m, D'))`) across ALL FOUR branch-covering degrees `SMALL_D = [5, 7, 9, 11]` plus `(12, 2)`
(`126 + 1,716 + 24,310 + 352,716 + 66 = 378,934` exhaustive inputs), verifies strict invariants (I1)–(I3) at every
step on `D ∈ {5, 7}`, verifies exact `G_Q = U(m, D − 1) + m` across ALL 10 listed `PARAMS`, AND exhaustively tests
`build_query(9, 5)` on all `126 × 512 = 64,512` `(rank, coin)` pairs. Every single one of the **17** rule-level
construction branches (and all **289** source lines) fired by all 10 listed `PARAMS` is fired inside these
exhaustively tested small cases (`missing_branches = []`, `0` missing lines):

| Construction branch | `SMALL_D` firings | `PARAMS` (10 pts) firings | Exhaustive `(m, D)` cases firing it |
|---|---:|---:|---|
| `block_hull_collapse` | `2` | `726` | `(21,11)`×2 |
| `carry_kb0` | `890` | `15,709` | `(9,5)`×31, `(13,7)`×115, `(17,9)`×249, `(21,11)`×495 |
| `carry_kb1` | `864` | `15,423` | `(9,5)`×47, `(13,7)`×112, `(17,9)`×254, `(21,11)`×451 |
| `const_zero` | `28` | `130` | `(9,5)`×4, `(13,7)`×6, `(17,9)`×8, `(21,11)`×10 |
| `iv_hull_collapse` | `1` | `27` | `(21,11)`×1 |
| `rule1_skip_t1` | `32` | `140` | `(9,5)`×5, `(13,7)`×7, `(17,9)`×9, `(21,11)`×11 |
| `rule2_trim_rem_w` | `212` | `2,010` | `(9,5)`×15, `(13,7)`×35, `(17,9)`×63, `(21,11)`×99 |
| `rule3_cap_prefix_skip` | `15` | `174` | `(9,5)`×1, `(13,7)`×1, `(17,9)`×4, `(21,11)`×9 |
| `rule4_normal_kb0` | `763` | `14,457` | `(9,5)`×18, `(13,7)`×92, `(17,9)`×213, `(21,11)`×440 |
| `rule4_normal_kb1` | `660` | `13,626` | `(9,5)`×31, `(13,7)`×77, `(17,9)`×193, `(21,11)`×359 |
| `rule4b_1step_kb0` | `10` | `213` | `(9,5)`×2, `(13,7)`×2, `(17,9)`×2, `(21,11)`×4 |
| `rule4b_1step_kb1` | `17` | `190` | `(9,5)`×1, `(13,7)`×3, `(17,9)`×5, `(21,11)`×8 |
| `rule4b_multistep_kb1` | `7` | `110` | `(13,7)`×1, `(17,9)`×2, `(21,11)`×4 |
| `rule4b_pend_skip` | `18` | `590` | `(13,7)`×2, `(17,9)`×4, `(21,11)`×12 |
| `rule5_guarded` | `239` | `2,139` | `(9,5)`×18, `(13,7)`×41, `(17,9)`×71, `(21,11)`×109 |
| `rule5_t1_dom` | `2` | `2` | `(9,5)`×2 |
| `rule5_unguarded` | `5` | `11` | `(9,5)`×2, `(13,7)`×1, `(17,9)`×1, `(21,11)`×1 |

#### 4.4 Reconstruction: `G_R = G_beta(m, D) + w·(4·V(m − 1, r) − 1) + 3·(w − 1)`

Given client state `(q_1, v', q_2, c)` (already available from `Query` with zero gates) and server answers
`a_1, a_2` (`B = V(m − 1, r)` blocks of `w` bits each), `build_reconstruct(m, D, w)` has three stages:

1. **Joint two-server scalar coefficients `β̃_1(E), β̃_2(E)` (`G_beta(m, D)` gates):**
   Built by `add_antipodal_drop_p0_betas_both(c, q1, vp, q2, m, D)` in four tightly shared sub-stages:

   **(a) Complement-input `DROP-p0` scalar subcircuit `_add_drop_p0_betas_both_comp_v` (`G_beta^{drop}(m, D)` gates):**
   Takes `(q_1, v', q_2)` directly (absorbing `v = ~v'` into 4-bit gate truth tables with zero NOT gates) and
   exploits the four cross-server tail identities on `T = {p_0^{cap}, …, m − 2}` (where `v'_{1, k} = v'_{2, k} = ~v'_{k+1}`,
   `q'_{1, k} = q_{1, k + 1}`, `q'_{2, k} = q_{1, k + 1} ⊕ ~v'_{k + 1}`):
   - *Shared across both servers (`shared(m, D) = p_0^{cap} + (m − r + 1) + (2m − 2) + r` gates):*
     - `dv_k = v'_k ⊕ v'_{k + 1} = v_k ⊕ v_{k + 1}` for `0 ≤ k < p_0^{cap}` (`p_0^{cap}` gates);
     - `q1_{pref} = ⊕_{p=0}^{m − r} q_{1, p}` (`m − r` gates, saving intermediate wire `q1_{pref, 3r+1} = ⊕_{p=0}^{3r} q_{1, p}`
       at `p = 3r` with `0` extra gates), plus `q1_{par} = q1_{pref} ⊕ parQ_1(E_{tail})` (`1` gate), where
       `E_{tail} = {m − r, …, m − 2}`: `m − r + 1` gates;
     - `g_{par} = XNOR(v'_0, q_{1, 1} ∨ ¬v'_1) ⊕ ⊕_{p=2}^{m − 1} (q_{1, p} ∨ ¬v'_p)` (`2m − 2` gates, using truth
       table `0b1101` for `q_{1, p} ∨ ¬v'_p`);
     - `tail_nvq_qq[k] = v'_{k + 1} ∧ q_{1, k + 1} = (¬v_{k + 1}) ∧ q_{1, k + 1}` for `k ∈ T` (`r` gates, shared
       across both servers because `(¬v_{k + 1}) ∧ (q_{1, k + 1} ⊕ v_{k + 1}) = (¬v_{k + 1}) ∧ q_{1, k + 1}`).
   - *Per-server base (`4·p_0^{cap} + 3·v_{p_0}^{last}` gates each):*
     `seen_p` (`p_0^{cap} − 1` ORs), `ṽ_{p_0}` (`3·v_{p_0}^{last}` gates using `0b0100` for `x ∧ ¬y` and `0b0001` for
     `¬x ∧ ¬y`), `q'_k = seen_k ∧ q_{k + 1}` for `k < p_0^{cap}` (`p_0^{cap}` ANDs), `v'_k = XNOR(v'_k, seen_k ∧ dv_k)`
     for `k < p_0^{cap}` (`2·p_0^{cap}` gates; for `k ∈ T`, `(v'_{k + 1}, 1)` is a signed literal absorbed into
     consuming 2-input gates), and `g_{bit} = (¬ṽ_{p_0}) ∨ g_{par}` (`1` gate). Sum:
     `(p_0^{cap} − 1) + 3·v_{p_0}^{last} + p_0^{cap} + 2·p_0^{cap} + 1 = 4·p_0^{cap} + 3·v_{p_0}^{last}`.
   - *Per-server subset body (`2·body_common + 2·parq_0 − parq_{skip} − (2^r − 1 − r) − (r + 1)` gates):*
     - `allS[E]` (`2 ≤ |E| ≤ r`): `V(m − 1, r) − m` per server, minus `2^r − 1 − r` shared tail CSE gates (`E ⊆ T`).
     - `u_1[{k}]`: `2` gates for `k < p_0^{cap}` and `1` gate for `k ∈ T` (reusing `tail_nvq_qq[k]`): `p_0^{cap} + m − 1`
       per server; `u_1[E]` (`2 ≤ |E| ≤ r`): `3·(V(m − 1, r) − m)` per server.
     - `parQ[E]` (`2 ≤ s ≤ r`, `E ⊆ [h_s]`): `parq_0(m, D) = Σ_{s=2}^{r} C(h_s, s)` on server 1, and
       `parq_0(m, D) − parq_{skip}(m, D)` on server 2 (omitting pure tail `E ⊆ T`, since under `allS[E] = 1`,
       `q_{2, k + 1} = ¬q_{1, k + 1}` gives `parQ_2(E) = (|E| mod 2) ⊕ parQ_1(E)`).
     - `β_j^{drop}(E)`: `0` (`s = 0`); `2·(V(m − 1, r − 2) − 1)` (`1 ≤ s ≤ r − 2`); `4·C(m − 1, r − 1)` (`s = r − 1`)
       minus `1` `p_{adj}` gate on server 1 (`E_{tail}` reuses `q1_{pref}`) and `r` `p_{adj}` gates on server 2 (all `r`
       tail `(r − 1)`-subsets reuse `q1_{pref}` or `p_{adj, 1}(E)` directly); `3·C(m − 1, r)` (`s = r`).
     Exact total for sub-stage (a): `G_beta^{drop}(m, D)`.

   **(b) Shared threshold popcount DP `_add_threshold_popcount_opt` (`2·(14·r^2 − 2·r)` new gates):**
   For each server `j ∈ {1, 2}`, compute `ge_j[t] = 1[|q_j| ≥ t]` for `t ∈ [r + 1, 3r + 1]` via the monotone DP
   `dp_j[i, t] = 1[|q_{j, 0..i − 1}| ≥ t]` for `i = 1, …, 4r + 1` and `t ∈ [max(1, i − 3r), min(i, 3r + 1)]`.
   A standalone DP has `Σ_{i=2}^{3r+1} (2i − 2) + Σ_{d=1}^{r} 2·(3r + 1 − d) = (9r^2 + 3r) + (5r^2 + r) = 14r^2 + 4r`
   gates per server. Three exact reuse identities eliminate exactly `6r` gates per server:
   1. *Row `t = 1`, `2 ≤ i ≤ 3r` (`3r − 1` gates saved by CSE):* `dp_j[i, 1] = dp_j[i − 1, 1] ∨ q_{j, i − 1}` is
      identical to `seen_{j, i − 1}` already built in sub-stage (a).
   2. *Cell `(i = 3r + 1, t = 1)` (`1` gate saved by parity override):* Notice that `dp_j[3r + 1, 1]` feeds ONLY the
      bottom diagonal `(3r + 1 + d, 1 + d)` (`d = 0, …, r`) ending at `ge_j[r + 1]`. It affects `ge_j[r + 1]` ONLY
      when `dp_j[3r + 1, 2] = 0` (i.e., `|q_{j, 0..3r}| ≤ 1`) AND all `r` tail bits `q_{j, 3r + 1}, …, q_{j, 4r}`
      equal `1`. Under `|q_{j, 0..3r}| ≤ 1`, `1[|q_{j, 0..3r}| ≥ 1] = |q_{j, 0..3r}| mod 2` identically!
      - On server 1, `|q_{1, 0..3r}| mod 2 = q1_{pref, 3r+1}` (already built in sub-stage (a)).
      - On server 2, when all `r` tail bits of `q_2` are `1`, `|q_2| = |q_{2, 0..3r}| + r`; since
        `|q_2| ≡ |q_1| + D ≡ |q_1| + 1 (mod 2)`, we have `|q_{2, 0..3r}| mod 2 = q1_{par} ⊕ 1 ⊕ (r mod 2)`
        (reusing `q1_{par}`, with any negation absorbed into the consuming gate `dp_2[3r + 1, 1] ∧ q_{2, 3r + 1}`).
   3. *Row `t = 2`, `2 ≤ i ≤ 3r + 1` (`3r` AND gates saved by CSE):* For `i = 2`, `dp_j[2, 2] = q_{j, 0} ∧ q_{j, 1} = q'_{j, 0}`;
      for `3 ≤ i ≤ 3r + 1`, the AND term `dp_j[i − 1, 1] ∧ q_{j, i − 1} = seen_{j, i − 2} ∧ q_{j, i − 1} = q'_{j, i − 2}`
      is already built in sub-stage (a) (`1 + (3r − 1) = 3r` saved gates).

   Net new gates per server: `(14r^2 + 4r) − ((3r − 1) + 1 + 3r) = 14r^2 − 2r`; across both servers: `2·(14r^2 − 2r)`.

   **(c) Subset `q'`-threshold counters `ge_cnt_j(E, k) = 1[|E ∩ Q_j^*| ≥ k]` (`2·g_{gecnt}(m, D)` new gates):**
   For each server `j ∈ {1, 2}` and `E ⊆ [m − 1]` (`1 ≤ |E| = s ≤ r`):
   - `s = 1`: `ge_cnt_j({k}, 1) = q'_{j, k}` (`0` gates).
   - Prefix subsets `E = {0, …, s − 1}` (`2 ≤ s ≤ r`): by Lemma 6(4), `ge_cnt_j(E, k) = dp_j[s + 1, k + 1]` for all
     `1 ≤ k ≤ s` (always inside the DP table since `2 ≤ k + 1 ≤ s + 1 ≤ r + 1 < 3r + 1`): `0` new gates!
   - Non-prefix `s = 2` (`C(m − 1, 2) − 1` pairs `{a, b}`): `ge_cnt_j({a, b}, 1) = q'_{j, a} ∨ q'_{j, b}` (`1` gate
     each). By Lemma 6(3), `ge_cnt_j({a, b}, 2) = q'_{j, a} ∧ q'_{j, b}` is NOT used at `s = 2` and is needed as a
     parent for `s ≥ 3` iff `r ≥ 3` and `b < m − 2` (`C(m − 2, 2) − 1` non-prefix pairs).
   - Non-prefix `3 ≤ s ≤ r` (`C(m − 1, s) − 1` subsets `E = E' ∪ {k_0}`): `1` OR (`k = 1`), `2(s − 2)` gates
     (`2 ≤ k ≤ s − 1`), and `1` AND (`k = s`), totaling `2s − 2` gates per subset.
   Exact total across both servers: `2·g_{gecnt}(m, D)`.

   **(d) Threshold selectors `ge_E` and final ANDs `β̃_j(E) = β_j^{drop}(E) ∧ ge_E` (`2·g_{comb}(m, D) + new_par_0 + new_par_1` new gates):**
   For each server `j ∈ {1, 2}`:
   - `s = 0` (`E = ∅`): `ge_∅ = ge_j[D]` (`0` gates), `β̃_j(∅) = β_j^{drop}(∅) ∧ ge_j[D]` (`1` gate).
   - `s = 1` (`m − 1` sets): `ge_E = ge_j[D + 1] ∨ ((¬q'_{j, k}) ∧ ge_j[D − 1])` (`2` gates) + final AND (`1` gate) = `3·(m − 1)`.
   - `s = 2` (`C(m − 1, 2)` pairs `E = {a, b}`): by Lemma 6(3), `par_{a, b} = q'_{j, a} ⊕ q'_{j, b}` is already
     computed as `parQ_j({a, b})` in sub-stage (a) whenever `b < h_2` (except `a ≥ p_0^{cap}` on server 2), so only
     `new_par_0 = C(m − 1, 2) − C(h_2, 2)` new XORs are emitted on server 1 and
     `new_par_1 = C(m − 1, 2) − (C(h_2, 2) − C(h_2 − p_0^{cap}, 2))` on server 2. The rest of Lemma 6(3) uses `4`
     gates + `1` final AND = `5 = 2·2 + 1` gates per pair.
   - `3 ≤ s ≤ r` (`C(m − 1, s)` sets): Lemma 6(2) uses `2s` gates + `1` final AND = `2s + 1` gates per set.
   Summing gives `2·g_{comb}(m, D) + new_par_0(m, D) + new_par_1(m, D)`.

   All remaining gate input wire pairs across sub-stages (a)–(d) are disjoint (verified with **0 dead gates** and
   exact equality against explicitly built circuits on `D ∈ {5, 7, 9, 11}`, up to `1,116,901` gates!), giving exact
   `G_beta(m, D)`.

2. **Bitwise accumulator (`w·(4·V(m − 1, r) − 1)` gates):**
   For each copy `cp ∈ [w]` independently, compute `(a_{1, E}[cp] ∧ β̃_1(E)) ⊕ (a_{2, E}[cp] ∧ β̃_2(E))` (`3` gates
   per `E`) and XOR all `B = V(m − 1, r)` terms (`B − 1` gates): `w·(4·V(m − 1, r) − 1)` gates. Because
   `β̃_j(∅) = β_j^{drop}(∅) ∧ 1[|q_j| ≥ D]` is non-constant, all `2B` AND gates are necessary.

3. **Copy selection (`3·(w − 1)` gates):**
   Select bit `c ∈ [w]` of `acc` via the standard `w`-way multiplexer tree `M(w, 1)` (`3·(w − 1)` gates).

Summing stages 1–3 gives exact `G_R = G_beta(m, D) + w·(4·V(m − 1, r) − 1) + 3·(w − 1)`.

### 5. No-padding verification (`rules.md` §5) and local ODC audit

Every listed native point satisfies all five no-padding rules of §5:
1. **No unused stored bits:** Every block `u ∈ {0, 1}^{m − 1}` stores `T[u] = f(y_hi(u))` (`|y_hi(u)| ≥ D`), depends
   on `C(|y_hi(u)|, D) ≥ 1` database bits, and is read and forwarded in full on query `q = u‖0` (`E = ∅`).
2. **No ignored or duplicate message bits:** Every bit of `q_j ∈ {0, 1}^m` is uniformly independent and enters
   `Answer_j`; every block of `a_j` (`V(m − 1, r)` distinct folded addresses) enters `Reconstruct` with a distinct
   non-constant coefficient `β̃_j(E)`.
3. **No removable gates or reads (ODC-verified):** Using the shipped scanner `checkers/odc_scan.py`:
   - `build_unrank_circuit` (restricted ODC over all valid ranks): **0 removable gates** on `(9, 4)` (`171` gates)
     and `(13, 6)` (`487` gates).
   - `build_answer` (**full-wire** ODC over all `2^9` queries): **0 removable gates** on `(9, 5)` (`54` gates).
   - `add_antipodal_drop_p0_betas_both` (**full-wire** ODC over all `126 × 512 = 64,512` `(S', q_1)` pairs with exact
     protocol relation `q_2 = q_1 ⊕ ~v'`): **0 removable gates** on `(9, 5)` (`1,128` gates).
   - `build_preprocess_1bit` (**full-wire** ODC): **0 removable gates** on `(5, 3)` (`18` gates).
   - `costs.py` exposes `point()`, `native_points()`, `direct_sums()`, and `small_case_test()`, which exhaustively
     evaluates the coin-free procedure-defined `build_unrank_circuit(m, D')` on **100% of all valid inputs**
     across all four branch-covering cases `D ∈ {5, 7, 9, 11}` plus `(12, 2)` (`378,934` inputs, `17/17` rule-level
     branches, `289/289` source-line coverage), verifies exact `G_Q = U(m, D − 1) + m` across all 10 `PARAMS`
     plus all `64,512` `(rank, coin)` pairs of `build_query(9, 5)`, verifies strict invariants (I1)–(I3) on
     `D ∈ {5, 7}`, checks exact `Z(9, 5)`, `G_A` (`D ∈ {5, 7, 9}`), `G_beta` (`D ∈ {5, 7, 9}`), `G_R` (`D ∈ {5, 7}`),
     and runs end-to-end PIR simulation on `(9, 5)` with `w = 4` (`467,918` checks in ~2.5 s).
4. **No static duplicate reads:** Proved in §4.2 (`p_0(q) ∉ σ_q(E_1) ∪ σ_q(E_2) ⇒ addr_j(E_1) ≠ addr_j(E_2)` for all
   `E_1 ≠ E_2`).
5. **No error-only subcircuits:** `ε_c = ε_p = 0` (perfect).

### 6. Native points and headline direct sum at `n = 10^{14}`

`costs.py` declares 10 native points `m9D5, m13D7, …, m45D23` (odd `D ∈ {5, 7, …, 23}`, `m = 2D − 1`) and 5
Pareto-optimal nominated direct sums at `k = 14` (`n = 10^{14}`). The two headline native points are:

- **`m33D17`** (`m = 33, D = 17, r = 8`): `n0 = 38,233,804,308,480`, `S = 140,737,488,355,328`,
  `R = B = 15,033,173`, `U = 492,607,012,864`, `G_A = 251`, `G_P = 1,742,562,628,796,416`,
  `C_q = 33`, `C_a = 492,607,012,864`, `G_Q = 8,360`, `G_R = 1,971,557,020,612`.
- **`m29D15`** (`m = 29, D = 15, r = 7`): `n0 = 2,541,445,447,680`, `S = 8,796,093,022,208`,
  `R = B = 1,683,218`, `U = 55,155,687,424`, `G_A = 219`, `G_P = 93,819,713,617,920`,
  `C_q = 29`, `C_a = 55,155,687,424`, `G_Q = 5,598`, `G_R = 220,735,903,091`.

Under the §5.3 nominated direct sum `2·m33D17 + 10·m29D15` (`2·n_X + 10·n_Y = 101,882,063,093,760 ≥ 10^{14}`),
exact scored costs at `n = 10^{14}` are:

- **`W = 1,536,770,902,660`** (`1.537T`: **32.54×** lower than Half-DB `50.00T` within `S ≤ 4n`, and **−23.02%**
  vs. plain antipodal FD `1.996T`)
- **`S = 369,435,906,932,736`** (`3.6944n ≤ 4n`)
- **`C = 1,536,770,900,030`**
- **`L = 6,150,473,086,780`**
- **`P = 4,792,758,300,704,768`** (`47.93n`, `180×` lower than `m41D11` `863P`).

### 7. Relation to published work

- **Source.** Odd-degree binary finite-difference two-server PIR with 4 KiB block packing follows Henzinger and
  Ragavan (*Two-Server Private Information Retrieval in Sublinear Time and Quasilinear Space*, EUROCRYPT 2026) and
  the challenge's `fd-table-4KiB` baseline; the capped mod-2 Euler coordinate-drop (`DROP-p0`) technique builds on
  our prior validated `fd-table-4KiB-euler-drop-p0` submission (`c4350ed`).
- **What is new here.** Combining antipodal evaluation-table folding at `m = 2D − 1` (`S = w·2^{m − 1}`) with
  capped `DROP-p0` requires three new constructions: (1) a `32r − 5`-gate (`54` at `r = 2`) folded coordinate-drop
  server address generator exploiting `y_p = q_p ⊕ ¬seen_p` and `σ_q(m − 2) = m − 1`; (2) a coin-free
  complement-unranking circuit `build_unrank_circuit(m, D − 1)` (`G_Q = U(m, D − 1) + m`); and (3) a 0-ODC joint
  two-server reconstruction circuit fusing `DROP-p0` (`v = ~v'`) with a CSE-shared, parity-overridden threshold
  popcount DP (`14r^2 − 2r` new gates/server), prefix-subset `dp[(s + 1, k + 1)]` reuse, and `s = 2` `parQ`
  reuse. Together with `2·m33D17 + 10·m29D15`, this establishes a new `W`-within-`4n` record of **`1.537T`**
  (**32.54×** below Half-DB `50.00T`).
