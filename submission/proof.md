# Block-Parallel Pairwise-Parity 3-Block PIR (`pp3-4KiB`) at `n = 10^{14}` (`S ≤ 1.0n` and `S ≤ 1.1n` Server-Work Records)

> Written against `rules.md` revision 6.4, sections 2 to 8. This submission is 100% self-contained (zero external
> `prior_results` dependencies), proves **100% closed-form** exact costs (zero procedure-defined counts), and
> introduces **Block-Parallel Pairwise-Parity 3-Block PIR (`pp3-4KiB`)**: partitioning the database into `b` banks
> of three 4 KiB blocks `(X_0, X_1, X_2)`, Server 1 stores the `3b` raw blocks (`S_1 = 1.0n`, `G_{P,1} = 0`) and
> Server 2 stores the `3b` pairwise XORs `(X_1 ⊕ X_2, X_0 ⊕ X_2, X_0 ⊕ X_1)` (`S_2 = 1.0n`, `G_{P,2} = 1.0n`).
> Using a shared 2-bit query `(q_1, q_2) ∈ {0, 1, 2}^2` (`q_1 = r`, `q_2 = (-t - r) mod 3`, where `r` is derived
> from `K ≥ 128` uniform binary coins via an exact `(4K − 6)`-gate mod-3 recurrence), each server reads exactly
> `1` of the `3` blocks per bank at hard-wired constant base `3·blk + q_j` with **zero server answer gates**
> (`G_{A,1} = G_{A,2} = 0`), **perfect correctness (`ε_c = 0`)**, and **exact one-server privacy `ε_p = 2^{-K}`**
> (`0` on Server 1, exact `2^{-K}` on Server 2).
>
> At `n = 10^{14}`, combining `1 × PP3_b1017252603_K128` (`n_0 = 99,999,999,885,312`, `S = 0.9999999989n`) with
> `1 × P1_b2` (`n_0 = 131,072`, `S = 65,536`, Block-Parallel Half-DB) via `rules.md` §5.3 (`direct_sum`, `a = b = 1`)
> fits **strictly inside `S ≤ 1.0n`** (`S = 99,999,999,950,848 = 0.9999999995n ≤ 10^{14}`) and sets new concrete
> server-work records in **BOTH the `S ≤ 1.0n` and `S ≤ 1.1n` regimes**:
> - **`W = 33,333,333,360,640`** (`33.333T` — **`−33.33%`** below headline `S ≤ 1.0n` / `S ≤ 1.1n` `076f3d6`
>   `50.000T`, and **`−11.11%`** below non-headline `S ≤ 1.0n` `832eec9` `37.500T`),
> - **`S = 99,999,999,950,848`** (`0.9999999995n ≤ 1.0n`),
> - **`C = 33,333,333,360,642`** (`33.333T`),
> - **`L = 133,335,368,145,188`** (`133.335T` — **`−55.55%`** below `076f3d6` `300.000T`),
> - **`P = 199,999,999,836,160`** (`2.000n`),
> - **`ε_c = 0` (`perfect`), `ε_p = 2^{-128}` (`k_p = 128`, exact)**.

Notation. `w = 32768 = 2^{15}` (one 4 KiB block). `[N] = {0, …, N − 1}`. `⊕` is XOR over `F_2`. All gate counts
are exact integers over the 2-input Boolean basis of `rules.md` §3.

---

## 0. Theorem Statements and Exact Headline Parameters

**Declared parameter range (`costs.py`):**
- `params`: `Theorem A (pp3-4KiB): integer b >= 1, integer K >= 128, w = 32768; Theorem B (p1-halfdb-4KiB): integer b1 >= 1, w = 32768`

### Theorem A (`pp3-4KiB`: Block-Parallel Pairwise-Parity 3-Block PIR)
Let `w = 32768 = 2^{15}` and let `b ≥ 1`, `K ≥ 128` be integers. Put `M = b·w`, `n_0 = 3·M = 3·b·w`,
`w_b = ⌈log_2 b⌉` (`0` if `b = 1`), `l_b = ⌈log_2(3b)⌉`, and

    G_div3(b) = 0             if b = 1,
                5·w_b − 2     if b ≥ 2 and l_b = w_b + 1,
                5·w_b − 1     if b ≥ 2, l_b = w_b + 2, and 3·b ≤ 5·2^{w_b − 1},
                5·w_b         if b ≥ 2, l_b = w_b + 2, and 3·b > 5·2^{w_b − 1}.

There is a two-server PIR scheme for databases of `n_0 = 3·b·w` bits, with **perfect correctness (`ε_c = 0`)**
and **exact one-server privacy error `ε_p = 2^{-K}` (`k_p = K`)**, whose exact per-server quantities are:

| Quantity | Server 1 | Server 2 | Headline `PP3_b1017252603_K128` (`b=1,017,252,603, K=128`) |
|---|---|---|---|
| `n_0` | `3·M` | `3·M` | `99,999,999,885,312` |
| `S_j` (bits stored) | `3·M` | `3·M` | `99,999,999,885,312` |
| `R_j` (read nodes) | `b` | `b` | `1,017,252,603` |
| `B_j` (distinct blocks read) | `b` | `b` | `1,017,252,603` |
| `U_j` (distinct stored bits used) | `M` | `M` | `33,333,333,295,104` |
| `G_{A,j}` (answer gates) | `0` | `0` | `0` |
| `G_{P,j}` (preprocessing gates) | `0` | `3·M` | `0` (S1) / `99,999,999,885,312` (S2) |
| `C_{q,j}`, `C_{a,j}` (message lengths) | `2`, `M` | `2`, `M` | `2`, `33,333,333,295,104` |

and, for the client,

    G_Q = G_div3(b) + 4·K + 3,
    G_R = 4·M + 2·b + 2·w − 7.

At `b = 1,017,252,603, K = 128`: `w_b = 30`, `l_b = 32 = w_b + 2`, `3·b = 3,051,757,809 > 2,684,354,560 = 5·2^{29}`,
so `G_div3(b) = 150`, `G_Q = 150 + 512 + 3 = 665`, and `G_R = 133,335,367,751,151`.

### Theorem B (`p1-halfdb-4KiB`: Block-Parallel Half-DB)
For `w = 32768 = 2^{15}` and any integer `b_1 ≥ 1`, putting `M_1 = b_1·w` and `n_0 = 2·M_1`, there is a two-server
PIR scheme with **perfect correctness (`ε_c = 0`)** and **perfect one-server privacy (`ε_p = 0`)** whose exact
identical per-server quantities (`j ∈ {1, 2}`) are:
`S_j = M_1`, `R_j = B_j = b_1`, `U_j = C_{a,j} = M_1`, `G_{A,j} = G_{P,j} = C_{q,j} = 0`, `G_Q = 0`, and
`G_R = 3·(2·M_1 − 1)`. At `b_1 = 2` (`P1_b2`): `n_0 = 131,072`, `S_j = U_j = C_{a,j} = 65,536`, `R_j = B_j = 2`,
`G_R = 393,213`.

### Headline Nominated Direct Sum at `n = 10^{14}` (`rules.md` §5.3)
Combining `1 × PP3_b1017252603_K128` (`X`, `ε_c = 0, ε_p = 2^{-128}`) and `1 × P1_b2` (`Y`, `ε_c = 0, ε_p = 0`)
via `rules.md` §5.3 (`direct_sum`, `a = 1, b = 1`):
- Coverage: `n_X + n_Y = 99,999,999,885,312 + 131,072 = 100,000,000,016,384 ≥ 10^{14}`.
- Privacy & correctness: `ε_c = max(0, 0) = 0` (`perfect`), `ε_p = 2^{-128} + 0 = 2^{-128}` (`k_p = 128`).
- Reference conversion circuits (`checker/reference_circuits.py`): `D(10^{14}, 99999999885312) = 93`,
  `E(10^{14}, 99999999885312) = 63`, `D(10^{14}, 131072) = 0` (`131,072 = 2^{17}`), plus `3` final mux gates.
- Exact scored costs:
  - **`W = 32768·(1,017,252,603 + 2) + 0 = 33,333,333,360,640`** (`33.333T`),
  - **`S = 99,999,999,885,312 + 65,536 = 99,999,999,950,848`** (`0.9999999995n ≤ 1.0n`),
  - **`C = (2 + 0) + (33,333,333,295,104 + 65,536) = 33,333,333,360,642`** (`33.333T`),
  - **`L = 665 + 0 + 93 + 63 + 0 + 133,335,367,751,151 + 393,213 + 3 = 133,335,368,145,188`** (`133.335T`),
  - **`P = 99,999,999,950,848 + 99,999,999,885,312 + 0 = 199,999,999,836,160`** (`2.000n`).

---

## 1. Scheme Descriptions (Theorems A and B)

### 1.1 Theorem A (`pp3-4KiB`)
**Index.** View the `n_0 = 3·b·w` database bits as `b` banks (`blk ∈ [b]`), each holding three aligned `w`-bit
4 KiB blocks `(X_0[blk], X_1[blk], X_2[blk])`, with bit `X_t[blk][u] = x_{(3·blk + t)·w + u}` for `t ∈ {0, 1, 2}`
and `u ∈ [w]`. Because `w = 2^{15}`, the binary index `i ∈ [3·b·w]` splits by pure wiring (`0` gates) into the low
`15` bits `i_low = i mod w ∈ [w]` and the remaining `l_b = ⌈log_2(3b)⌉` bits `x = ⌊i / w⌋ ∈ [0, 3b)`. Dividing `x`
by `3` yields `blk = ⌊x / 3⌋ ∈ [b]` and `t = x mod 3 ∈ {0, 1, 2}` (encoded as `(t_0, t_1) ∈ {(0, 0), (1, 0), (0, 1)}`).

**Data structures and block layout (asymmetric, zero gaps).** Both structures occupy `3b` contiguous 4 KiB blocks
(`S_1 = S_2 = 3·b·w = 3·M` bits, zero alignment gaps):
- **Server 1 (`G_{P,1} = 0`):** For every `blk ∈ [b]`, block `3·blk + v` (`v ∈ {0, 1, 2}`) stores the raw block
  `X_v[blk]` directly by wiring (`0` preprocessing gates).
- **Server 2 (`G_{P,2} = 3·M`):** For every `blk ∈ [b]`, the three blocks `3·blk + {0, 1, 2}` store the three
  bitwise pairwise XORs:
  - Block `3·blk + 0`: `Y_0[blk] = X_1[blk] ⊕ X_2[blk]`,
  - Block `3·blk + 1`: `Y_1[blk] = X_0[blk] ⊕ X_2[blk]`,
  - Block `3·blk + 2`: `Y_2[blk] = X_0[blk] ⊕ X_1[blk]`.

**Query.** The client computes `(blk, t) = divmod(x, 3)`, draws `K ≥ 128` uniform binary coins
`c = (c_0, …, c_{K − 1}) ∈ {0, 1}^K`, reduces `c` modulo `3` to `r = (r_0, r_1) ∈ {(0, 0), (1, 0), (0, 1)}` via the
recurrence of §4.2, and sets:

    q_1 = r ∈ {0, 1, 2},     q_2 = (−t − r) mod 3 ∈ {0, 1, 2},     use_{s2} = [t ≠ r] ∈ {0, 1}.

It sends the 2-bit unsigned integer `q_1` to Server 1 and `q_2` to Server 2 (`C_{q,1} = C_{q,2} = 2`), and retains
client state `(blk, i_low, use_{s2})`.

**Answer (zero gates on both servers).** Server `j ∈ {1, 2}` receives the 2-bit wire vector `q_j ∈ {0, 1, 2}`.
For each `blk ∈ [b]`, read node `blk` uses hard-wired constant base `3·blk` (free by `rules.md` §3) and offset
`q_j`, reading block `3·blk + q_j ∈ [0, 3b)` with **zero address gates**. Server `j` outputs the concatenation
`a_j ∈ {0, 1}^M` of all `b` read blocks directly (`G_{A,j} = 0`, `R_j = B_j = b`, `U_j = C_{a,j} = M`).

**Reconstruction.** Given `a_1, a_2 ∈ {0, 1}^M` and `(blk, i_low, use_{s2})`, the client forms
`y[pos] = a_1[pos] ⊕ (use_{s2} ∧ a_2[pos])` for `pos ∈ [M]` and selects bit `(blk, i_low)` of `y` via the
block-factored multiplexer of §4.4.

### 1.2 Theorem B (`p1-halfdb-4KiB`)
Index `i ∈ [2·b_1·w]` splits by LSB wiring into `h = i mod 2` and `pos = ⌊i / 2⌋ ∈ [b_1·w]`. Server 1 stores the
`M_1 = b_1·w` even-indexed bits (`b_1` aligned blocks, `G_{P,1} = 0`), Server 2 stores the `M_1` odd-indexed bits
(`b_1` aligned blocks, `G_{P,2} = 0`). Query sends empty strings (`C_q = 0, G_Q = 0`). Each server reads and sends
its `b_1` blocks (`R = B = b_1, U = C_a = M_1, G_A = 0`). Reconstruct interleaves `a_1, a_2` into `2·M_1` wires and
selects bit `i` via the canonical multiplexer tree `M(2·M_1, 1)` (`G_R = 3·(2·M_1 − 1)`).

---

## 2. Correctness Proof (`ε_c = 0`, Perfect)

Fix any database `X`, any index `i = (3·blk + t)·w + i_low` (`blk ∈ [b], t ∈ {0, 1, 2}, i_low ∈ [w]`), and any coin
string `c ∈ {0, 1}^K` giving `r ∈ {0, 1, 2}`. Server 1 returns block `3·blk + r`, namely `X_r[blk]`, at bank `blk`;
Server 2 returns block `3·blk + q_2`, namely `Y_{q_2}[blk]`, at bank `blk`, where `q_2 = (−t − r) mod 3`.
- **Case 1 (`r = t`):** Then `use_{s2} = [t ≠ r] = 0`, so `y[blk, i_low] = X_t[blk][i_low] ⊕ (0 ∧ Y_{q_2}[blk][i_low]) = X_t[blk][i_low] = x_i`.
- **Case 2 (`r ≠ t`):** Then `use_{s2} = 1`. Since `t, r ∈ {0, 1, 2}` are distinct, `t + r + q_2 ≡ 0 (mod 3)` implies
  `{t, r, q_2} = {0, 1, 2}` (the three distinct residues mod `3` sum to `3 ≡ 0 (mod 3)`, while `q_2 = t` would give
  `r ≡ −2t ≡ t`, contradicting `r ≠ t`, and `q_2 = r` would give `t ≡ −2r ≡ r`, contradiction). Therefore
  `Y_{q_2}[blk] = ⊕_{v ≠ q_2} X_v[blk] = X_t[blk] ⊕ X_r[blk]`, and
  `y[blk, i_low] = X_r[blk][i_low] ⊕ (X_t[blk][i_low] ⊕ X_r[blk][i_low]) = X_t[blk][i_low] = x_i`.

In all cases the reconstructed bit equals `x_i` identically (`ε_c = 0`, perfect). For `P1(b_1)`, interleaving
even and odd bits restores the full `2·M_1`-bit database and `M(2·M_1, 1)` selects bit `i` identically (`ε_c = 0`). ∎

---

## 3. Exact Privacy Proof (`ε_p = 2^{-K}` for `PP3`, `ε_p = 0` for `P1`)

For `PP3(b, K)` (`K ≥ 2`), let `r_K ∈ {0, 1, 2}` be the output of the `K`-coin recurrence:
`r_2 = (c_0 + 2·c_1) mod 3`, and `r_{j + 1} = (2·r_j + c_j) mod 3` for `j = 2, …, K − 1`.

**Lemma 1 (Exact Coin-Reduction Distribution).** Over uniform `c ∈ {0, 1}^K`, let `a_v(K) = |{c ∈ {0, 1}^K : r_K(c) = v}|`
for `v ∈ {0, 1, 2}`. Then for every integer `K ≥ 2`:
- If `K` is even: `(a_0(K), a_1(K), a_2(K)) = ((2^K + 2)/3,\ (2^K − 1)/3,\ (2^K − 1)/3)`.
- If `K` is odd: `(a_0(K), a_1(K), a_2(K)) = ((2^K + 1)/3,\ (2^K + 1)/3,\ (2^K − 2)/3)`.

*Proof by induction on `K ≥ 2`.* Base `K = 2`: `(c_0, c_1) ∈ {(0, 0), (1, 1)}` gives `r_2 = 0`, `(1, 0)` gives
`r_2 = 1`, and `(0, 1)` gives `r_2 = 2`, so `(a_0(2), a_1(2), a_2(2)) = (2, 1, 1) = ((4+2)/3, (4−1)/3, (4−1)/3)`.
Inductive step `K → K + 1`: checking `(2·r + c) mod 3` over `(r, c) ∈ {0, 1, 2} × {0, 1}` gives:
- `2·r + c ≡ 0 ⟺ (r, c) ∈ {(0, 0), (1, 1)}`, so `a_0(K + 1) = a_0(K) + a_1(K)`;
- `2·r + c ≡ 1 ⟺ (r, c) ∈ {(0, 1), (2, 0)}`, so `a_1(K + 1) = a_0(K) + a_2(K)`;
- `2·r + c ≡ 2 ⟺ (r, c) ∈ {(1, 0), (2, 1)}`, so `a_2(K + 1) = a_1(K) + a_2(K)`.
Substituting `(u + 1, u, u)` (`u = (2^K − 1)/3`, even `K`) yields `(2u + 1, 2u + 1, 2u)` with `2u = (2^{K+1} − 2)/3`;
substituting `(v + 1, v + 1, v)` (`v = (2^K − 2)/3`, odd `K`) yields `(2v + 2, 2v + 1, 2v + 1)` with
`2v + 1 = (2^{K+1} − 1)/3`. ∎

**Theorem A Privacy.**
- **Server 1:** `q_1 = r_K(c)` does not depend on the index `i` at all, so `SD(q_1(i), q_1(i')) = 0` for all `i, i'`.
- **Server 2:** For index `i` with `t = ⌊i / w⌋ mod 3`, `q_2(i) = (−t − r_K(c)) mod 3`. Since `r ↦ (−t − r) mod 3`
  is a bijection on `{0, 1, 2}`, for any two indices `i, i'` with residues `t, t'`:
  - If `t = t'`, `q_2(i)` and `q_2(i')` are identically distributed (`SD = 0`).
  - If `t ≠ t'`, by Lemma 1 the distribution of `r_K` puts probability `p^*` on one unique outlier residue
    (`v^* = 0` if `K` even, `v^* = 2` if `K` odd) and probability `p_0` on the other two residues, where
    `|p^* − p_0| = 1 / 2^K = 2^{-K}`. The maps `r ↦ (−t − r) mod 3` and `r ↦ (−t' − r) mod 3` send `v^*` to
    two **distinct** residues `(−t − v^*) mod 3 ≠ (−t' − v^*) mod 3`. Thus `q_2(i)` and `q_2(i')` agree on the
    third residue and differ by `+2^{-K}` and `−2^{-K}` on the two outlier images, giving

        SD(q_2(i), q_2(i')) = (1 / 2)·(|+2^{-K}| + |−2^{-K}| + 0) = 2^{-K}

    **identically** for every `t ≠ t'`.

Hence the worst-case one-server statistical distance across all databases `x`, all pairs `i, i'`, and both servers
is **exactly `ε_p = 2^{-K}`**, whose exact `rules.md` §7 encoding is integer `k_p = K` (`K ≥ 128`). For `P1(b_1)`,
queries are empty strings so `ε_p = 0` (`perfect`). ∎

---

## 4. Explicit Circuits and Exact Closed-Form Gate Counts

### 4.1 Preprocessing (`G_{P,1} = 0`, `G_{P,2} = 3·M` for `PP3`; `G_{P,j} = 0` for `P1`)
For `PP3(b, K)`, Server 1 wires all `3·M` database bits directly (`0` gates). Server 2 computes for each
`blk ∈ [b]` and `u ∈ [w]` the three distinct 2-input XORs `X_1[blk][u] ⊕ X_2[blk][u]`, `X_0[blk][u] ⊕ X_2[blk][u]`,
and `X_0[blk][u] ⊕ X_1[blk][u]`: exact `G_{P,2} = 3·M` XOR gates, all distinct and output-level irredundant.

### 4.2 Query (`G_Q = G_div3(b) + 4·K + 3` for `PP3`; `G_Q = 0` for `P1`)
`build_pp3_query(b, K)` consists of three disjoint, zero-NOT, `0`-ODC stages:
1. **Bounded division by 3 (`G_div3(b)` gates):** `build_div3_bounded(x, b)` computes `(blk, t) = divmod(x, 3)` on
   `x ∈ [0, 3b)` (`l_b = ⌈log_2(3b)⌉` bits, `w_b = ⌈log_2 b⌉` quotient bits):
   - `b = 1`: `x ∈ {0, 1, 2}` is already `t`, `blk` is empty (`0` gates).
   - `b ≥ 2, l_b = w_b + 1`: top 2 bits `(r_1, r_0) ∈ {0, 1, 2, 3}` reduce in `3` gates: `q_{w_b − 1} = r_1 ∧ r_0`,
     `rem_1 = r_1 ∧ ¬r_0`, `rem_0 = r_0 ∧ ¬r_1`, followed by `w_b − 1` restoring steps (`5` gates each):
     exact `3 + 5·(w_b − 1) = 5·w_b − 2` gates.
   - `b ≥ 2, l_b = w_b + 2`: every `x < 3b ≤ 3·2^{w_b}` has top 2 bits `(b_1, b_0) ∈ {0, 1, 2}` (`0` gates). Step
     `w_b − 1` processes `a = x_{w_b − 1}` (`xv = a + 2·b_0 + 4·b_1 ∈ {0, …, 5}`): `ab_0 = b_0 ∧ a`,
     `q = b_1 ∨ ab_0 = [xv ≥ 3]`, `rem_0 = a ⊕ q`. If `3·b ≤ 5·2^{w_b − 1}`, then `xv ≤ 4` (never `5`), so
     `b_1 ∧ a = 0`, `q ∧ a = ab_0`, and `rem_1 = b_0 ⊕ ab_0` (`4` gates on step 1 -> exact `5·w_b − 1` gates);
     otherwise `rem_1 = b_0 ⊕ (q ∧ a)` (`5` gates on step 1 -> exact `5·w_b` gates). Each remaining step
     `j = w_b − 2, …, 0` uses the same exact 5-gate restoring step (`ab_0, q_j, nr_0, q_j ∧ a, nr_1`).
2. **Exact `K`-coin mod-3 reducer (`4·K − 6` gates):** `build_mod3_coins(c_0, …, c_{K − 1})` computes
   `r_K = (r_0, r_1) ∈ {(0, 0), (1, 0), (0, 1)}`:
   - Base (`c_0, c_1`, `2` gates): `r_0 = c_0 ∧ ¬c_1`, `r_1 = ¬c_0 ∧ c_1` (`r_2 = (c_0 + 2·c_1) mod 3`).
   - Each step `j = 2, …, K − 1` (`4` gates): given `(r_0, r_1) ∈ {(0, 0), (1, 0), (0, 1)}` and `c_j ∈ {0, 1}`,
     `m = r_1 ⊕ c_j`, `nr_0 = m ∧ ¬r_0`, `nz = r_0 ∨ r_1`, `nr_1 = ¬m ∧ nz`. Direct verification on all `6` valid
     inputs `(r, c_j) ∈ {0, 1, 2} × {0, 1}` confirms `nr_0 + 2·nr_1 = (2·(r_0 + 2·r_1) + c_j) mod 3` identically.
   Total: `2 + 4·(K − 2) = 4·K − 6` gates (`506` gates at `K = 128`).
3. **Query map `(t, r) ↦ (q_2, use_{s2})` (`9` gates):** Set `q_1 = (r_0, r_1)` (`0` gates). Compute:
   `d_0 = t_0 ⊕ r_0`, `d_1 = t_1 ⊕ r_1`, `use_{s2} = d_0 ∨ d_1`,
   `q_{2, 0} = (d_1 ∧ ¬d_0) ∨ (t_0 ∧ r_0)`, `q_{2, 1} = (d_0 ∧ ¬d_1) ∨ (t_1 ∧ r_1)`.
   *Correctness on all 9 pairs `(t, r) ∈ {0, 1, 2}^2`:* Since `t_0 ∧ t_1 = r_0 ∧ r_1 = 0`, `use_{s2} = [t ≠ r]`.
   When `d_1 = 1`, exactly one of `t, r` equals `2` (so its bit `0` is `0`), whence `d_0 = 0 ⟺ (t, r) ∈ {(0, 2), (2, 0)}`;
   combining with `(t_0 ∧ r_0) = [(t, r) = (1, 1)]` gives `q_{2, 0} = 1 ⟺ (−t − r) mod 3 = 1`. Symmetrically,
   `q_{2, 1} = 1 ⟺ (t, r) ∈ {(0, 1), (1, 0), (2, 2)} ⟺ (−t − r) mod 3 = 2`. Total: `9` gates.

Total `Query` gate count: **`G_Q = G_div3(b) + (4·K − 6) + 9 = G_div3(b) + 4·K + 3`** (`665` at `b = 1,017,252,603, K = 128`).

### 4.3 Answer (`G_{A,1} = G_{A,2} = 0`, `R_j = B_j = b`, `U_j = C_{a,j} = M`)
Each read node `blk ∈ [b]` uses hard-wired constant base `3·blk` and offset `q_j ∈ {0, 1, 2}` (`0` gates). Because
`3·blk + q_j ∈ [3·blk, 3·blk + 2]` are pairwise disjoint across `blk ∈ [b]` and strictly in `[0, 3b)`, all `b`
reads hit distinct blocks (`B_j = R_j = b`) and all `b·w = M` output wires connect directly to `a_j` (`U_j = M`).

### 4.4 Reconstruction (`G_R = 4·M + 2·b + 2·w − 7` for `PP3`; `G_R = 3·(2·M_1 − 1)` for `P1`)
For `PP3(b, K)` (`w = 2^{15}`, `M = b·w`):
1. **Conditional XOR (`2·M` gates):** `y[pos] = a_1[pos] ⊕ (use_{s2} ∧ a_2[pos])` for `pos ∈ [M]`.
2. **Power-of-two one-hot decoder (`2·w − 4` gates):** `build_oh_pow2` decodes `i_low ∈ [w]` (`15` bits) into `w`
   signed literals `oh[0 .. w − 1]` using `Σ_{j=1}^{14} 2^{j + 1} = 2^{16} − 4 = 2·w − 4` gates (`65,532` gates).
3. **Per-block inner products (`(2·w − 1)·b = 2·M − b` gates):** For each `blk ∈ [b]`, form `w` positive terms
   `oh[u] ∧ y[blk·w + u]` (`w` gates, absorbing literal polarities with `0` NOTs) and OR them in a binary tree
   (`w − 1` gates), yielding `blk_w[blk] = y[blk·w + i_low]`.
4. **Block multiplexer (`3·(b − 1)` gates):** `build_mux_tree(blk_w, blk)` selects `blk_w[blk]` via `b − 1`
   three-gate two-way multiplexers `u ⊕ (s ∧ (u ⊕ v))` (`0` gates if `b = 1`).

Total `Reconstruct` gate count: `2·M + (2·w − 4) + (2·M − b) + 3·(b − 1) = 4·M + 2·b + 2·w − 7` (`133,335,367,751,151`
at `b = 1,017,252,603, w = 32768`). For `P1(b_1)`, `build_mux_tree` on the `2·M_1` interleaved wires uses exact
`3·(2·M_1 − 1)` gates.

---

## 5. No-Padding Verification (`rules.md` §5) and `full=True` ODC Audit

1. **No unused stored bits (§5 kind 1):** Every block `3·blk + v` (`v ∈ {0, 1, 2}`) on both servers is read on valid
   queries (probability `≈ 1/3 > 0`), and every read bit enters `a_j` (`U_j = b·w`, zero gaps).
2. **No ignored or duplicate message bits (§5 kind 2):** Both bits of `q_j ∈ {(0, 0), (1, 0), (0, 1)}` address
   reads and are non-constant and non-equal; every bit of `a_j` enters `Reconstruct`.
3. **No removable gates or reads (§5 kind 3, verified `total_odc_removable == 0` under `checkers/odc_scan.py` `full=True`):**
   - `build_pp3_query(b, K)` (`b = 1..7, K = 2..4`, exhaustive over all `3b × 2^K` valid `(x, c)` vectors):
     **`0` removable gates (`const = in = oth = not = 0`)**.
   - `build_mod3_coins(K)` (`K = 2..8`, exhaustive over all `2^K` coin vectors): **`0` removable gates**.
   - `build_pp3_prep_s2(b, w_rec)` (`b = 1, w_rec = 2`, exhaustive): **`0` removable gates**.
   - `build_pp3_reconstruct(b, p_w = 2)` (`b = 1, 2, 3`, exhaustive on `b = 1`, full index/flag coverage on `b = 2, 3`):
     **`0` removable gates (`const = in = oth = not = 0`)**.
   - `build_p1_reconstruct(b_1, w_rec = 4)` (`b_1 = 1, 2`): **`0` removable gates**.
   - Actual headline `build_pp3_query(1017252603, 128)` (`665` gates): **`0` dead gates, `0` NOT gates, `0` duplicate/complementary binary gates**.
   - `costs.py` `small_case_test()` exhaustively verifies `div3` (`b = 1..20`), `mod3_coins` (`K = 2..12` + exact
     counts), `build_pp3_query` (`b = 1..8, K = 2..5`), full end-to-end 2-server PIR simulation & exact `SD = 2^{-K}`
     privacy verification on `b ∈ {1, 2, 3, 5}, K ∈ {2, 3, 4}`, `P1(1..2)` end-to-end PIR, and the actual headline
     `Query(1017252603, 128)`.
4. **No static duplicate reads (§5 kind 4):** Distinct `blk ∈ [b]` address disjoint 3-block ranges (`B_j = R_j = b`).
5. **No error-only subcircuits (§5 kind 5):** `ε_c = 0` (`perfect`); `K = 128` is the exact minimum coin count
   achieving `ε_p = 2^{-K} ≤ 2^{-128}` (`K = 127` violates `rules.md` §7 with `SD = 2^{-127} > 2^{-128}`).

---

## 6. Headline Point and Exact Scores at `n = 10^{14}`

The nominated direct sum `1 × PP3_b1017252603_K128 + 1 × P1_b2` at `n = 10^{14}` achieves:
- **`W = 33,333,333,360,640`** (`33.333T` — **`−33.33%`** vs. headline `S ≤ 1.0n` & `S ≤ 1.1n` `076f3d6` `50.000T`,
  and **`−11.11%`** vs. non-headline `S ≤ 1.0n` `832eec9` `37.500T`),
- **`S = 99,999,999,950,848`** (`0.9999999995n ≤ 1.0n` strictly),
- **`C = 33,333,333,360,642`** (`33.333T`),
- **`L = 133,335,368,145,188`** (`133.335T` — **`−55.55%`** vs. `076f3d6` `300.000T`),
- **`P = 199,999,999,836,160`** (`2.000n`),
- **`ε_c = 0` (`perfect`), `ε_p = 2^{-128}` (`k_p = 128`)**.

---

## 7. Relation to Published Work

Our construction relates to classical multi-server PIR and coded-storage PIR — Chor, Goldreich, Kushilevitz, and
Sudan (*Private Information Retrieval*, FOCS 1995 / JACM 1998); Beimel, Ishai, and Malkin (*PIR with Preprocessing*,
CRYPTO 2000); Shah, Rashmi, and Ramchandran (*One Extra Bit of Download Ensures Perfectly Private Information
Retrieval*, ISIT 2014); Fazeli, Vardy, and Yaakobi (*PIR with Low Storage Overhead: Coding instead of Replication*,
2015); and our prior parity-split construction `parity-split-4KiB` (`832eec9`, which stores `4` odd + `3` even
blocks per `6` database blocks for `S = (7/6)n`, requiring a `1/2`-weight Half-DB mix to fit inside `S ≤ 1.0n`
at `W = 37.50T`):

1. **Asymmetric Uncoded/Pairwise-Parity 3-Block Storage (`S = 1.0n`, `W = (1/3)n`):** Instead of replicating
   symmetric `4 + 3` parity tables at `S = (7/6)n`, storing the `3` raw blocks on Server 1 and the `3` pairwise
   XORs on Server 2 achieves **exact `1.0n` storage per server** while still reading only **`1/3` of the database
   per server** (`G_{A,1} = G_{A,2} = 0`, `G_{P,1} = 0`, `G_{P,2} = 1.0n`) via the bijective mod-3 query coupling
   `(q_1, q_2) = (r, (−t − r) mod 3)`.
2. **Exact `2^{-K}` Mod-3 Coin Reduction (`4K − 6` gates) & Block-Factored Reconstruction (`4M` gates):** Sampling
   `r ∈ {0, 1, 2}` from `K = 128` uniform binary coins achieves exact statistical distance `2^{-128}` in `506` gates
   with zero rejection-sampling failure (`ε_c = 0`), while block-factored chunk multiplexing cuts client reconstruction
   from `5M` to `4M` gates (`133.34T`), cutting `S ≤ 1.0n` server work from `50.00T` (`076f3d6`) / `37.50T` (`832eec9`)
   down to **`33.333T`** (`−33.33%` / `−11.11%`).
