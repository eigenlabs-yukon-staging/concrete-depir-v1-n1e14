# Zero-Omission Colex Euler Coordinate-Drop (`ZO-Colex-DROP-p0`) + Block-Parallel Parity-Split Hybrid Two-Server PIR at 4 KiB (`rules.md` rev 6.4)

> Written against `rules.md` revision 6.4, sections 2 to 8. This submission is 100% self-contained (zero external
> `prior_results` dependencies) and proves three theorems at 4 KiB record width (`w = 32768 = 2^{15}`):
> - **Theorem A (`zo-colex-drop-p0-4KiB`):** For any odd integer `D = 2r + 1 ≥ 5` (`r ≥ 2`) and any integer `m`
>   with `D + r ≤ m ≤ 2D` (`k = m − D`, so `r ≤ k ≤ D`), we store ONLY the `V(m, k)` potentially nonzero evaluations
>   `{f(y) : |y| ≥ D}` in truncated colex rank order, paired with capped mod-2 Euler coordinate-drop (`DROP-p0`)
>   and a provably exact polynomial-time server answer circuit (`GA_zo = Phase1 + Phase2 + V(m − 1, r)·G_adder(m, k)`
>   with zero cross-leaf Phase-3 sharing and zero ODC gates).
> - **Theorem B (`block-parallel-parity-split-4KiB`):** For any integer `b ≥ 1`, block-parallel Half-DB `P1(b)` and
>   block-parallel `k = 3` balanced parity-split `P3(b)` share a single `2`-gate server address decoder across all
>   `b` blocks (zero duplicated query-only subcircuits, zero kind-3 padding) and use an exact 0-ODC bounded divider
>   `G_div3(b)` in `Query`.
> - **Theorem C (`parity-split-mix-4KiB`):** For any integers `b_3 ≥ 1, b_1 ≥ 1`, the `1 + 1` direct sum
>   `PSmix(b_3, b_1) = 1·P3(b_3) ⊕ 1·P1(b_1)` combines one `P3(b_3)` bank and one `P1(b_1)` bank using a single
>   canonical reference circuit `E(n_mix, 6·b_3·w)` and `M(2, 1)` (`3` gates), with `G_{A,j} = 2`.
>
> At `n = 10^{14}` within the `S ≤ 2n` storage regime, the nominated direct sum
> `1·ZO35D21 + 1·PSmix_100796748_63508963` establishes a new concrete server-work record:
> **`W = 15,982,461,686,120`** (`15.982T`, **`−23.15%`** below the prior `S ≤ 2n` record `32a029b` `20.796T`,
> **`−34.74%`** below `832eec9` `24.491T`, and **`3.128×`** below Half-DB `50.000T`), at
> **`S = 199,999,999,934,464`** (`1.999999999n ≤ 2n`), **`C = 15,528,551,743,527`** (`−25.33%`),
> **`L = 72,900,916,892,986`** (`−13.02%`), and **`P = 2,290,855,767,801,856`**.

Notation. `w = 32768 = 2^{15}` (one 4 KiB block). `C(a, b)` is the binomial coefficient, zero when `b < 0` or
`b > a`. `V(m, t) = Σ_{s=0}^{min(m, t)} C(m, s)` for `t ≥ 0` and `0` for `t < 0`. `[m] = {0, …, m − 1}`.
For `U ⊆ [m]`, `1_U ∈ {0, 1}^m` is its indicator vector, `supp(y) = {p ∈ [m] : y_p = 1}`, `|y| = |supp(y)|`,
and `~y = y ⊕ 1^m`. All polynomial arithmetic is over `F_2`; `⊕` is XOR.

---

## 0. Theorem Statements and Exact Headline Parameters

**Declared parameter range (`costs.py`):**
- `params`: `Theorem A (zo-colex-drop-p0-4KiB): odd integer D = 2*r + 1 >= 5, integer m with D + r <= m <= 2*D, w = 32768; Theorem B (block-parallel-parity-split-4KiB): integer b >= 1, w = 32768; Theorem C (parity-split-mix-4KiB): integers b3 >= 1, b1 >= 1, w = 32768`

### Theorem A (`zo-colex-drop-p0-4KiB`)
Let `D = 2r + 1 ≥ 5` (`r ≥ 2`) be an odd integer, and let `m` be any integer satisfying `D + r ≤ m ≤ 2D`. Put
`k = m − D` (so `r ≤ k ≤ D`, `m = D + k`, and `p_0^{cap} = m − r − 1 = k + r ≥ 2r ≥ 4`,
`v_{p_0}^{last} = m − r − 3 = k + r − 2 ≥ 2r − 2 ≥ 2`), and `B = V(m − 1, r)`. Note that `k ≥ r` implies
`B = V(m − 1, r) ≤ V(m, k)`. There is a two-server PIR scheme for databases of `n_0 = w·C(m, D) = w·C(m, k)` bits,
with perfect correctness (`ε_c = 0`) and perfect one-server privacy (`ε_p = 0`), whose circuits have identical
per-server costs (`j ∈ {1, 2}`):

| Quantity | Exact formula | Headline `ZO35D21` (`m=35, D=21, k=14, r=10`) |
|---|---|---:|
| `n_0` | `w·C(m, D)` | `76,020,429,619,200` |
| `S_j` (bits stored) | `w·V(m, k)` | `174,798,583,365,632` |
| `R_j` (read nodes) | `V(m − 1, r)` | `208,791,332` |
| `B_j` (distinct blocks read, worst case) | `V(m − 1, r)` | `208,791,332` |
| `U_j` (distinct stored bits used, worst case) | `w·V(m − 1, r)` | `6,841,674,366,976` |
| `G_{A,j}` (answer gates) | `GA_zo(m, D)` (§4.2) | `453,909,942,630` |
| `G_{P,j}` (preprocessing gates) | `w·D·V(m, k − 1)` | `2,074,341,228,675,072` |
| `C_{q,j}`, `C_{a,j}` (message lengths) | `m`, `w·V(m − 1, r)` | `35`, `6,841,674,366,976` |

and, for the client,

    G_Q = U(m, k) + m,
    G_R = G_{β,zo}(m, D) + w·(4·V(m − 1, r) − 1) + 3·(w − 1),

where:
- `GA_zo(m, D) = g_zq + g_ts + g_st + g_tk + g_A + V(m − 1, r)·G_adder(m, k)` is the exact polynomial-time gate
  count of `build_zo_answer(m, D)` proved in §4.2 (`G_adder(m, k)` is the procedure-defined gate count of the
  single-leaf Colex adder `_emit_colex_leaf_adder(m, k)`, e.g. `G_adder(35, 14) = 1,611`);
- `U(m, k)` is the exact procedure-defined gate count of the coin-free complement-unranking circuit
  `build_unrank_circuit(m, k)` (§4.3, e.g. `U(35, 14) = 9,852`, `G_Q(35, 21) = 9,887`), exhaustively verified on
  100% of all valid inputs across 10 branch-covering small cases (`380,439` inputs, `16/16` rule-level branches);
- `G_{β,zo}(m, D)` is the exact closed-form gate count of the joint two-server scalar reconstruction-coefficient
  circuit `add_zo_drop_p0_betas_both(m, D)` proved in §4.4 (`G_{β,zo}(35, 21) = 18,770,766,922`,
  `G_R(35, 21) = 27,385,468,300,359`):

      G_{β,zo}(m, D) = G_β^{drop}(m, D) + 2·g_{thresh}(m, D) + 2·g_{gecnt}(m, D)
                       + 2·g_{comb}(m, D) + new_par_0(m, D) + new_par_1(m, D) − 2·p_0^{cap},

  with `h_s = m − r + s` for `2 ≤ s ≤ r − 2`, `h_s = m − 1` for `s ∈ {r − 1, r}`, `hi_pop = min(m, D + r)`, and

      G_β^{drop}(m, D) = (p_0^{cap} + (m − r + 1) + (2m − 2) + r)
                         + 2·(4·p_0^{cap} + 3·v_{p_0}^{last} + body_common(m, D))
                         + 2·Σ_{s=2}^{r} C(h_s, s) − Σ_{s=2}^{r} C(h_s − p_0^{cap}, s) − (2^r − 1 − r) − (r + 1),
      body_common(m, D) = 4·(V(m − 1, r) − m) + (p_0^{cap} + m − 1)
                          + 2·(V(m − 1, r − 2) − 1) + 4·C(m − 1, r − 1) + 3·C(m − 1, r),
      g_{thresh}(m, D)  = Σ_{i=2}^{m} Σ_{t=max(2, (D − r) − (m − i))}^{min(i, hi_pop)} ([t = i] + 2·[2 ≤ t < i]),
      g_{gecnt}(m, D)   = (C(m − 1, 2) − 1) + [r ≥ 3]·(C(m − 2, 2) − 1) + Σ_{s=3}^{r} (C(m − 1, s) − 1)·(2s − 2),
      g_{comb}(m, D)    = 1 + (m − 1)·(2 + [D + 1 ≤ m]) + C(m − 1, 2)·(4 + [D + 2 ≤ m])
                          + Σ_{s=3}^{r} C(m − 1, s)·(2·|{0 ≤ u < s : D − s + 2u ≤ m}| + [D + s ≤ m]),
      new_par_0(m, D)   = C(m − 1, 2) − C(h_2, 2),
      new_par_1(m, D)   = C(m − 1, 2) − (C(h_2, 2) − C(h_2 − p_0^{cap}, 2)).

### Theorem B (`block-parallel-parity-split-4KiB`)
For `w = 32768 = 2^{15}` and any integer `b ≥ 1`, putting `M = b·w`, `w_b = ⌈log_2 b⌉` (`0` if `b = 1`),
`l_b = ⌈log_2(3b)⌉`, and

    G_div3(b) = 0             if b = 1,
                5·w_b − 2     if b ≥ 2 and l_b = w_b + 1,
                5·w_b − 1     if b ≥ 2, l_b = w_b + 2, and 3·b ≤ 5·2^{w_b − 1},
                5·w_b         if b ≥ 2, l_b = w_b + 2, and 3·b > 5·2^{w_b − 1},

there are two perfectly correct, perfectly private two-server PIR schemes with
identical per-server costs (`j ∈ {1, 2}`):

- **`P1(b)` (Block-Parallel Half-DB):** `n_0 = 2M`, `S_j = M`, `R_j = B_j = b`, `U_j = C_{a,j} = M`,
  `G_{A,j} = G_{P,j} = C_{q,j} = G_Q = 0`, `G_R = 3·(2M − 1)`.
- **`P3(b)` (Block-Parallel `k = 3` Balanced Parity-Split):** `n_0 = 6M`, `S_j = 7M`, `R_j = B_j = 2b`,
  `U_j = C_{a,j} = 2M`, `G_{A,j} = 2` (ONE shared 2-gate even-half address decoder across all `b` blocks),
  `G_{P,j} = 5M`, `C_{q,j} = 4`, `G_Q = G_div3(b) + 8`, `G_R = 10M + 1`.

### Theorem C (`parity-split-mix-4KiB`)
For `w = 32768` and any integers `b_3 ≥ 1, b_1 ≥ 1`, the `1 + 1` direct sum `PSmix(b_3, b_1) = 1·P3(b_3) ⊕ 1·P1(b_1)`
is a perfectly correct, perfectly private two-server PIR scheme for `n_mix = (6·b_3 + 2·b_1)·w` bits with identical
per-server costs:
- `S_j = (7·b_3 + b_1)·w`, `R_j = B_j = 2·b_3 + b_1`, `U_j = C_{a,j} = (2·b_3 + b_1)·w`,
- `G_{A,j} = 2`, `G_{P,j} = 5·b_3·w`, `C_{q,j} = 4`,
- `G_Q = G_div3(b_3) + 8 + E(n_mix, 6·b_3·w)`, `G_R = (10·b_3 + 6·b_1)·w + 1`,
where `E(n_mix, 6·b_3·w)` is the canonical `rules.md` §5 reference threshold-subtraction circuit.
At `(b_3, b_1) = (100,796,748, 63,508,963)` (`PSmix_100796748_63508963`):
`n_0 = 23,979,570,429,952`, `S_j = 25,201,416,568,832`, `R_j = B_j = 265,102,459`,
`U_j = C_{a,j} = 8,686,877,376,512`, `G_{A,j} = 2`, `G_{P,j} = 16,514,539,192,320`, `C_{q,j} = 4`,
`G_div3(100,796,748) = 134` (since `w_b = 27`, `l_b = 29 = w_b + 2`, and `3·100,796,748 = 302,390,244 ≤ 335,544,320 = 5·2^{26}`),
`E(n_mix, 6·b_3·w) = 53`, `G_Q = 134 + 8 + 53 = 195`,
`G_R = 45,515,448,582,145`.

### Headline Nominated Direct Sum at `n = 10^{14}`
Combining `1 × ZO35D21` and `1 × PSmix_100796748_63508963` via `rules.md` §5.3 (`direct_sum`, `a = 1, b = 1`):
- Coverage: `76,020,429,619,200 + 23,979,570,429,952 = 100,000,000,049,152 ≥ 10^{14}`.
- **`W = 32768·(208,791,332 + 265,102,459) + (453,909,942,630 + 2) = 15,982,461,686,120`** (`15.982T`).
- **`S = 174,798,583,365,632 + 25,201,416,568,832 = 199,999,999,934,464`** (`1.999999999n ≤ 2n`).
- **`C = (35 + 4) + (6,841,674,366,976 + 8,686,877,376,512) = 15,528,551,743,527`**.
- **`L = 9,887 + 195 + D(10^{14}, n_ZO) + E(10^{14}, n_ZO) + D(10^{14}, n_PS) + 27,385,468,300,359 + 45,515,448,582,145 + 3 = 72,900,916,892,986`**
  (with canonical `D(10^{14}, n_ZO) = 84`, `E(10^{14}, n_ZO) = 57`, `D(10^{14}, n_PS) = 256`).
- **`P = 199,999,999,934,464 + 2,074,341,228,675,072 + 16,514,539,192,320 = 2,290,855,767,801,856`**.

---

## 1. Scheme Description for Theorem A (`zo-colex-drop-p0-4KiB`)

**Index and complement subset.** The index `i ∈ [n_0]` arrives as `⌈log_2 n_0⌉` binary wires. Because `w = 2^{15}`,
its low `15` bits are the copy index `c = i mod w` and its remaining `b = ⌈log_2 C(m, k)⌉` bits are the rank
`s = ⌊i / w⌋ ∈ [C(m, k)]` (both pure wiring). Let `S' ⊆ [m]` (`|S'| = k = m − D`) be the `s`-th `k`-subset of
`[m]` in colex order, and set `S = [m] \ S'` (`|S| = D`). Since `D + r ≤ m ≤ 2D`, we have `k ≤ D` and
`m − k = D ≥ 5`. Write `v' = 1_{S'}` and `v = 1_S = ~v'`.

**Polynomials.** Write the database as `w` copies. Copy `c ∈ [w]` places database bit `x_{w·rank([m] \ T) + c}` as
coefficient `a^c_T` for each `D`-subset `T ⊆ [m]`, defining the homogeneous degree-`D` multilinear polynomial over
`F_2`:

    f_c(y) = ⊕_{|T| = D} a^c_T · Π_{p ∈ T} y_p,    y ∈ {0, 1}^m.

Whenever `|y| < D`, no `D`-subset satisfies `T ⊆ supp(y)`, so `f_c(y) = 0` identically for every database `x`.

**Zero-omission table and truncated colex ranking (both servers identical).** Letting `u = ~y = y ⊕ 1^m`, we have
`|y| ≥ D ⟺ |u| ≤ k`. Thus only `V(m, k)` vectors `y ∈ {0, 1}^m` can have nonzero evaluations. For ANY bit vector
`u ∈ {0, 1}^m` (of arbitrary Hamming weight!), let `s' = min(|u|, k)` and let `0 ≤ p_0 < p_1 < … < p_{s' − 1} ≤ m − 1`
be the positions of the first `s'` one-bits of `u` from LSB to MSB. Define the **truncated colex rank**

    rank_colex(u) = (V(m, s' − 1) if s' > 0 else 0) + Σ_{j=0}^{s' − 1} C(p_j, j + 1).

**Lemma 1 (Exact Bijection and Automatic Overflow-Free Property).**
1. Restricted to `{u ∈ {0, 1}^m : |u| ≤ k}`, `rank_colex` is a bijection onto `{0, 1, …, V(m, k) − 1}`.
2. Extended to ALL `u ∈ {0, 1}^m` (including `|u| > k`), `0 ≤ rank_colex(u) ≤ V(m, k) − 1` identically.

*Proof.* For each fixed weight `s ∈ {0, …, k}`, standard colex ranking `u ↦ Σ_{j=0}^{s − 1} C(p_j, j + 1)` is a
bijection from `s`-subsets of `[m]` onto `{0, …, C(m, s) − 1}`. Offsetting weight `s` by `V(m, s − 1) = Σ_{t=0}^{s − 1} C(m, t)`
places the `s`-subsets into the disjoint contiguous interval `[V(m, s − 1), V(m, s))`, giving a bijection from
`{|u| ≤ k}` onto `[0, V(m, k))`. For `|u| > k`, the truncated tuple `0 ≤ p_0 < … < p_{k − 1} ≤ m − 1` is still a
valid `k`-subset of `[m]`, so `rank_colex(u)` equals the colex rank of that `k`-subset, which lies in
`[V(m, k − 1), V(m, k) − 1] ⊆ [0, V(m, k) − 1]`. ∎

Each server stores `V(m, k)` contiguous 4 KiB blocks `T[0], …, T[V(m, k) − 1]`, with block
`T[rank_colex(~y)]_c = f_c(y)` for every `|y| ≥ D` and `c ∈ [w]`. Total storage is `S_j = w·V(m, k)` bits (zero
alignment gaps, zero unused blocks). For every `y ∈ {0, 1}^m`,

    f_c(y) = 1[|y| ≥ D] · T[rank_colex(~y)]_c.                                              (★)

**Capped dropped coordinate `p_0(q)` and coordinate compression `σ_q`.** Given `q ∈ {0, 1}^m`, put
`p_0^{cap} = m − r − 1 = k + r` and define

    p_0(q) = min {p ∈ {0, …, p_0^{cap}} : q_p = 1}   if (q_0, …, q_{p_0^{cap}}) ≠ 0,
    p_0(q) = p_0^{cap}                                otherwise.

Let `σ_q : [m − 1] → [m] \ {p_0(q)}` be the unique order-preserving bijection: `σ_q(e) = e` for `e < p_0(q)` and
`σ_q(e) = e + 1` for `e ≥ p_0(q)`. Since `p_0(q) ≤ p_0^{cap} = m − r − 1`, we ALWAYS have `σ_q(e) = e + 1` for
all `e ∈ {p_0^{cap}, …, m − 2}`.

**Query.** From rank `s ∈ [C(m, k)]`, the client computes `v' = 1_{S'} ∈ {0, 1}^m` (`|S'| = k`), draws uniform
coins `z ∈ {0, 1}^m`, sets `q_1 = z` (wiring) and `q_{2, p} = z_p ⊕ (1 − v'_p) = XNOR(z_p, v'_p)` (`q_2 = z ⊕ 1_S`),
sends `q_1` to server 1 and `q_2` to server 2, and retains `(q_1, v', q_2, c)` in client state.

**Answer.** Server `j` receives `q_j ∈ {0, 1}^m`. For every subset `E ⊆ [m − 1]` with `|E| ≤ r` (in canonical
order), it computes `addr_j(E) = rank_colex(~(q_j ⊕ 1_{σ_{q_j}(E)})) ∈ [0, V(m, k))`, reads block
`T[addr_j(E)]`, and sends all `B = V(m − 1, r)` blocks (`w·V(m − 1, r)` bits). By Lemma 1, every address is
strictly in-bounds on every execution without clamping gates.

**Reconstruction.** From `(q_1, v', q_2)`, the client computes binary scalar coefficients
`β̃_j(E) = β_j^{drop}(E) ∧ 1[|q_j ⊕ 1_{σ_{q_j}(E)}| ≥ D]` (`j ∈ {1, 2}`, `|E| ≤ r`), accumulates
`acc = ⊕_{|E| ≤ r} ((β̃_1(E) ∧ a_{1, E}) ⊕ (β̃_2(E) ∧ a_{2, E}))` bitwise across `w` positions, and selects bit `c`
via the canonical multiplexer tree `M(w, 1)`.

---

## 2. Self-Contained Correctness Proof for Theorem A

Fix any database `x`, any index `i` (giving `c`, `S'`, and `S = [m] \ S'` with `|S| = D = 2r + 1`), and any coins
`z ∈ {0, 1}^m`. Drop the copy index `c` and write `f = f_c`.

**Lemma 2 (Finite-difference identity and half-ball split).** Letting `q_1 = z` and `q_2 = z ⊕ 1_S`,

    a_S = ⊕_{U ⊆ S} f(z ⊕ 1_U) = Σ_1 ⊕ Σ_2,    where    Σ_j = ⊕_{F ⊆ S, |F| ≤ r} f(q_j ⊕ 1_F).

*Proof.* By F₂-linearity check one monomial `g_T(y) = Π_{p ∈ T} y_p` (`|T| = D`): if `p ∈ S \ T`, pairing `U` with
`U △ {p}` cancels all terms; if `T = S`, the sum factors as `Π_{p ∈ S} ((z_p ⊕ 0) ⊕ (z_p ⊕ 1)) = 1`. Because
`|S| = 2r + 1` is odd, every `U ⊆ S` has either `|U| ≤ r` (`U = F`, `z ⊕ 1_U = q_1 ⊕ 1_F`) or `|S \ U| ≤ r`
(`U = S \ F`, `z ⊕ 1_U = q_2 ⊕ 1_F`), and never both. ∎

**Lemma 3 (Homogeneous-degree Euler identity over F₂).** For every `y' ∈ {0, 1}^m`,

    ⊕_{p ∈ supp(y')} f(y' ⊕ e_p) = (|y'| + 1)·f(y')   (mod 2).

*Proof.* On a single monomial `g_T` (`|T| = D`), if `T ⊈ supp(y')` both sides are `0`; if `T ⊆ supp(y')`, then
`g_T(y') = 1` and `g_T(y' ⊕ e_p) = 1` iff `p ∈ supp(y') \ T`. There are `|y'| − D ≡ |y'| + 1 (mod 2)` such `p`. ∎

**Lemma 4 (Coordinate elimination and capped boundary vanishing for all `D + r ≤ m ≤ 2D`).**
Fix `j ∈ {1, 2}`, write `q = q_j`, `p_0 = p_0(q)`, `S_j^* = σ_q^{-1}(S \ {p_0})`, and
`Q_j^* = σ_q^{-1}(supp(q) \ {p_0})`.
1. If `(q_0, …, q_{p_0^{cap}}) = 0`, then at most `m − 1 − p_0^{cap} = r` bits of `q` are `1`, so `|q| ≤ r`,
   `|q ⊕ 1_F| ≤ 2r < D`, and `|q ⊕ 1_{σ_q(E)}| ≤ 2r < D` for all `|F|, |E| ≤ r`; hence `Σ_j = 0` and
   `f(q ⊕ 1_{σ_q(E)}) = 0` identically for every database.
2. If `q_{p_0} = 1` and `p_0 ≥ m − r − 2`, then for every `F ⊆ [m]` with `p_0 ∈ F` and `|F| ≤ r`, bit `p_0` of
   `q ⊕ 1_F` is `0`, at most `m − 1 − p_0 ≤ r + 1` coordinates `> p_0` are `1`, and at most `|F \ {p_0}| ≤ r − 1`
   coordinates `< p_0` are `1` (as `q_p = 0` for all `p < p_0`); hence `|q ⊕ 1_F| ≤ (r + 1) + (r − 1) = 2r < D`,
   so `f(q ⊕ 1_F) = 0` identically for every database.
3. For every `q` with `q_{p_0} = 1` and every `F ⊆ S` with `p_0 ∈ F` and `|F| ≤ r`, setting `F' = F \ {p_0}` and
   `y' = q ⊕ 1_{F'}` gives `p_0 ∈ supp(y')` and `q ⊕ 1_F = y' ⊕ e_{p_0}`, so Lemma 3 yields

       f(q ⊕ 1_F) = (|y'| + 1)·f(y') ⊕ ⊕_{p ∈ supp(y') \ {p_0}} f(y' ⊕ e_p),

   in which every term has the form `f(q ⊕ 1_{σ_q(E)})` with `E ⊆ [m − 1]` and `|E| ≤ r`.

*Proof.* Immediate from `D = 2r + 1`, `p_0^{cap} = m − r − 1`, `f(y) = 0` for `|y| < D`, and Lemma 3. In (2),
replacing `v_{p_0}` by any bit `ṽ_{p_0} ∈ {0, 1}` when `p_0 ≥ m − r − 2` adds `0` identically to `Σ_j`. ∎

**Lemma 5 (Exact closed-form `DROP-p0` coefficients `β_j^{drop}(E)` and zero-omission coefficients `β̃_j(E)`).**
Put `v_{p_0}^{last} = m − r − 3 = k + r − 2 ≥ 2` (for all `r ≥ 2, k ≥ r`), and define
`ṽ_{p_0, j} = (q_{j, 0} ∧ ¬v'_0) ∨ ⋁_{p=1}^{v_{p_0}^{last} − 1} ((q_{j, p} ∧ ¬seen_{j, p−1}) ∧ ¬v'_p) ∨ (¬seen_{j, v_{p_0}^{last} − 1} ∧ ¬v'_{v_{p_0}^{last}})`,
which equals `1 − v'_{p_0(q_j)} = v_{p_0(q_j)}` whenever `p_0(q_j) ≤ v_{p_0}^{last} = m − r − 3`.
For each `j ∈ {1, 2}` and `E ⊆ [m − 1]` (`|E| ≤ r`), define `allS_j(E) = [E ⊆ S_j^*]`,
`u_{1, j}(E) = ṽ_{p_0, j} ∧ [|E \ S_j^*| = 1 \text{ and its unique element lies in } Q_j^*]`,
`parQ_j(E) = |E ∩ Q_j^*| mod 2`, `g_{par} = (¬v'_0) ⊕ ⊕_{p=1}^{m − 1} (q_{1, p} ∨ ¬v'_p)`, and
`g_{bit, j} = (¬ṽ_{p_0, j}) ∨ g_{par}`. Define `β_j^{drop}(E)` by:
- `β_j^{drop}(∅) = g_{bit, j}`,
- `1 ≤ |E| ≤ r − 2`: `β_j^{drop}(E) = (allS_j(E) ∧ g_{bit, j}) ∨ u_{1, j}(E)`,
- `|E| = r − 1`: `β_j^{drop}(E) = (allS_j(E) ∧ ((¬ṽ_{p_0, j}) ∨ (|q_j| ⊕ (r − 1) ⊕ parQ_j(E)))) ∨ u_{1, j}(E)`,
- `|E| = r`: `β_j^{drop}(E) = (allS_j(E) ∧ ¬(ṽ_{p_0, j} ∧ parQ_j(E))) ∨ u_{1, j}(E)`.

Set `β̃_j(E) = β_j^{drop}(E) ∧ 1[|q_j ⊕ 1_{σ_{q_j}(E)}| ≥ D]`. Then for every database, every `S` (`|S| = D`), and
every `z ∈ {0, 1}^m`,

    ⊕_{E ⊆ [m − 1], |E| ≤ r} β̃_j(E) ∧ T[rank_colex(~(q_j ⊕ 1_{σ_{q_j}(E)}))] = Σ_j.

*Proof.* By `(★)`, the LHS equals `⊕_{|E| ≤ r} β_j^{drop}(E)·f(q_j ⊕ 1_{σ_{q_j}(E)})`. By Lemma 4(1), if
`(q_{j, 0}, …, q_{j, p_0^{cap}}) = 0` both sides are `0`. Otherwise `q_{j, p_0} = 1`; by Lemma 4(2)–(3), expanding
every `F ⊆ S` with `p_0 ∈ F` via Euler and scaling by `ṽ_{p_0, j}` preserves `Σ_j` identically. Write `q = q_j`,
`S^* = S_j^*`, `Q^* = Q_j^*`, `ṽ = ṽ_{p_0, j}`. If `ṽ = 0`, only direct terms remain, giving `β_j^{drop}(E) = allS_j(E)`,
matching all four cases. If `ṽ = 1`, each `E` (`|E| ≤ r`) receives mod-2 contributions from: (i) direct term
`[E ⊆ S^*]`; (ii) diagonal Euler term `F' = E`: `(|q| + |E| + 1) mod 2` if `E ⊆ S^*` and `|E| ≤ r − 1`;
(iii) off-diagonal `F' = E \ {e}` (`e ∈ E`): `[e ∈ Q^* ∧ E \ {e} ⊆ S^*]`; (iv) off-diagonal `F' = E ∪ {e}`
(`e ∉ E`): `[e ∈ S^* \ (E ∪ Q^*) ∧ |E| ≤ r − 2]`.
- If `|E \ S^*| ≥ 2`, all four vanish and `allS_j(E) = u_{1, j}(E) = 0`.
- If `E \ S^* = {e^*}`, only (iii) at `e = e^*` fires, giving `[e^* ∈ Q^*] = u_{1, j}(E)` (disjoint from `allS_j(E) = 0`).
- If `E ⊆ S^*` (`allS_j(E) = 1`, `u_{1, j}(E) = 0`):
  - `|E| = r`: (i) + (iii) = `1 ⊕ parQ_j(E) = ¬parQ_j(E)`.
  - `|E| = r − 1`: (i) + (ii) + (iii) = `1 + (|q| + r) + parQ_j(E) ≡ |q| + (r − 1) + parQ_j(E) (mod 2)`.
  - `|E| ≤ r − 2`: (i) + (ii) + (iii) + (iv) ≡ `|q| + |S^* \ Q^*| = |supp(q) ∪ S| (mod 2)`. Since
    `supp(q_2) ∪ S = supp(q_1) ∪ S`, `|supp(q_j) ∪ S| mod 2` is identical on both servers. At coordinate `0`,
    `(q_{1, 0}, v_0) = (1, 0)` forces `q_{2, 0} = 1`, hence `p_0(q_1) = p_0(q_2) = 0` and
    `ṽ_{p_0, 1} = ṽ_{p_0, 2} = 0` (so `g_{par}` is unused on both servers); whenever either `ṽ_{p_0, j} = 1`,
    `q_{1, 0} ∨ v_0 = v_0 = ¬v'_0`, so `g_{par}` equals `|supp(q_j) ∪ S| mod 2`. ∎

**Lemma 6 (Compressed-coordinate weight-threshold identity for all `D + r ≤ m ≤ 2D`).**
Fix `j ∈ {1, 2}`, write `q = q_j`, `p_0 = p_0(q)`, and define `q'_{j, e} = seen_{j, e} ∧ q_{j, e + 1}` for
`0 ≤ e < p_0^{cap}` and `q'_{j, e} = q_{j, e + 1}` for `p_0^{cap} ≤ e ≤ m − 2`. Then `q'_{j, e} = q_{σ_q(e)}`
identically for ALL `q ∈ {0, 1}^m` and ALL `e ∈ [m − 1]`. Consequently, for every `E ⊆ [m − 1]` of size
`s = |E| ≤ r`, writing `c_E = Σ_{e ∈ E} q'_{j, e} ∈ {0, …, s}`, `ge_j[t] = 1[|q_j| ≥ t]` (`ge_j[t] = 0` for `t > m`),
and `ge_cnt_j(E, u) = 1[c_E ≥ u]` (`1 ≤ u ≤ s`):
1. `|q_j ⊕ 1_{σ_q(E)}| ≥ D ⟺ |q_j| ≥ D − s + 2·c_E`, with active thresholds in `[D − r, min(m, D + r)]`.
2. `1[|q_j ⊕ 1_{σ_q(E)}| ≥ D] = ge_j[D + s] ∨ ⋁_{u=0}^{s − 1} ((¬ge_cnt_j(E, u + 1)) ∧ ge_j[D − s + 2u])`
   (omitting any disjunct with threshold `> m`, which is identically `0`).
3. For `s = 2`, `E = {a, b}`, writing `par_{a, b} = q'_{j, a} ⊕ q'_{j, b}`:
   `1[|q_j ⊕ 1_{σ_q(E)}| ≥ D] = (ge_j[D + 2] ∨ (par_{a, b} ∧ ge_j[D])) ∨ ((¬ge_cnt_j(E, 1)) ∧ ge_j[D − 2])`
   (dropping `ge_j[D + 2]` when `D + 2 > m`, i.e. never since `m ≥ D + r ≥ D + 2`).
4. For every prefix subset `E = {0, 1, …, s − 1}` (`2 ≤ s ≤ r`) and every `u ∈ {1, …, s}`,
   `ge_cnt_j({0, …, s − 1}, u) = 1[|q_{j, 0..s}| ≥ u + 1]`.

*Proof.* Identical coordinatewise check of `q'_{j, e} = q_{σ_q(e)}` for `e < p_0`, `p_0 ≤ e < p_0^{cap}`, and
`e ≥ p_0^{cap}`. Flipping `σ_q(E)` changes Hamming weight by `s − 2·c_E`, proving (1). Monotonicity of `ge_j[t]`
in `t` gives (2), and direct case check `c_E ∈ {0, 1, 2}` gives (3). For (4), `s ≤ r < 2r ≤ p_0^{cap}`, so
`{0, …, s − 1} ⊆ {0, …, p_0^{cap} − 1}`; if `q_{0..s} = 0^{s+1}`, `c_E = 0` and `|q_{0..s}| = 0 < u + 1`;
otherwise `c_E = |q_{0..s}| − 1`, so `c_E ≥ u ⟺ |q_{0..s}| ≥ u + 1`. ∎

Combining Lemmas 1, 2, 5, and 6 across all `w` copies and selecting bit `c` yields `a^c_S = x_i` identically for
every database, index, and coin string (`ε_c = 0`, perfect).

---

## 3. Privacy for Theorem A

Server 1 receives `q_1 = z`, uniform on `{0, 1}^m` independent of `i`. Server 2 receives `q_2 = z ⊕ 1_S`; for every
fixed `S`, `z ↦ z ⊕ 1_S` is a bijection on `{0, 1}^m`, so `q_2` is also uniform on `{0, 1}^m` independent of `i`.
Hence statistical distance is `0` for every pair of indices (`ε_p = 0`, perfect).

---

## 4. Exact Circuits, Whole-Range Gate Count Proofs, and Worst-Case Resource Proofs (Theorem A)

### 4.1 Preprocessing: `G_{P,j} = w·D·V(m, k − 1)` (`build_zo_preprocess_1bit`)
For each copy `c ∈ [w]` independently, initialize `table[y] = x_y` for `|y| = D` and `table[y] = 0` for `|y| > D`
(ignoring all `|y| < D`). For `i = 0, …, m − 1` and every `y` with `|y| > D` and `y_i = 1`, update
`table[y] ← table[y] ⊕ table[y ⊕ e_i]` (free wire copy when `table[y] = 0`, one XOR gate when both operands are
nonzero). Finally wire `T[rank_colex(~y)]_c = table[y]` for all `|y| ≥ D`.

**Proposition 1.** After steps `0, …, i − 1`, `table[y]` is nonzero iff `|y| ≥ D` and `|y ∩ {i, …, m − 1}| ≤ D`.
Therefore an XOR gate executes at `(i, y)` iff `|y| ≥ D + 1`, `y_i = 1`, and `|y ∩ {i + 1, …, m − 1}| ≤ D − 1`.
For every `y` with `|y| ≥ D + 1`, exactly the `D` most-significant `1`-bits of `y` satisfy
`|y ∩ {i + 1, …, m − 1}| ≤ D − 1`. Since there are `V(m, k) − C(m, D) = V(m, k − 1)` vectors `y` with `|y| ≥ D + 1`,
each copy uses exactly `D·V(m, k − 1)` XOR gates, giving `G_{P,j} = w·D·V(m, k − 1)` across all `w` independent
copies. ∎

### 4.2 Server Answer: Exact `GA_zo(m, D)` and Exact Worst-Case `B_j = V(m − 1, r)`, `U_j = w·V(m − 1, r)`

**Worst-case distinct blocks `B_j` and used stored bits `U_j` (whole-range proof for `D + r ≤ m ≤ 2D`).**
The answer circuit has `R_j = V(m − 1, r)` read nodes, each reading one aligned `w`-bit block of `DS_j` at address
`rank_colex(~y_E(q)) ∈ [0, V(m, k))`. Hence on every execution `B_j ≤ R_j = V(m − 1, r)` and
`U_j ≤ w·B_j ≤ w·V(m − 1, r)`. To prove exact equality, take the execution `q = 1^m` (all-ones query):
- `p_0(1^m) = 0`, so `σ_{1^m}(e) = e + 1` for all `e ∈ [m − 1]`.
- For every `E ⊆ [m − 1]` with `|E| ≤ r`, `y_E(1^m) = 1^m ⊕ 1_{σ_{1^m}(E)}` has Hamming weight
  `|y_E(1^m)| = m − |E| ≥ m − r ≥ D` (because `m ≥ D + r`!).
- Therefore `u_E = ~y_E(1^m) = 1_{σ_{1^m}(E)}` satisfies `|u_E| = |E| ≤ r ≤ k` for EVERY `|E| ≤ r`.
- Since `E ↦ u_E` is injective on `{|E| ≤ r}` and `rank_colex` is a bijection on `{|u| ≤ k}` (Lemma 1), the
  `V(m − 1, r)` addresses `{rank_colex(u_E) : |E| ≤ r}` are **strictly pairwise distinct** indices in
  `{0, …, V(m, k) − 1}` (always valid since `r ≤ k ⇒ V(m − 1, r) ≤ V(m, k)`).
- Every bit of all `V(m − 1, r)` blocks is forwarded directly in `a_j`, so `B_j = V(m − 1, r)` and
  `U_j = w·V(m − 1, r)` hold **exactly** as worst-case values over the entire parameter range `D + r ≤ m ≤ 2D`. ∎

**Circuit structure (`build_zo_answer(m, D)`) and universal exact gate-count proof for `GA_zo(m, D)`.**
Given `q ∈ {0, 1}^m`, the circuit walks coordinates `p = 0, …, m − 1` over the `E`-prefix trie (`E ⊆ [m − 1]`,
`|E| ≤ r`), tracking the truncated zero-count `j ∈ {0, …, k − 1}` of `y_E[0..p − 1]` (equivalently the `1`-count
of `u_E = ~y_E`), accumulating the bit-slices `A[j][bit]` of `C(p_j, j + 1)`, and running a uniform per-leaf Colex
adder at `p = m − 1`:

1. **Shared `zero_q` / `first_q` chain (`g_zq = 2·p_0^{cap} − 3` gates):**
   `zero_q[0] = 1`, `zero_q[p + 1] = zero_q[p] ∧ ¬q_p`, and `first_q[p] = zero_q[p] ∧ q_p` for `0 ≤ p < p_0^{cap}`.
   At `p = 0`, `first_q[0] = q_0` and `zero_q[1] = ¬q_0` (`0` gates); at `p = 1`, `first_q[1]` is omitted because
   `(q_0 ∧ ¬q_1) ⊕ (¬q_0 ∧ q_1) = q_0 ⊕ q_1` is emitted directly in `base_st[1]`. Since `p_0^{cap} = k + r ≥ 4`,
   all remaining `(p_0^{cap} − 1) + (p_0^{cap} − 2) = 2·p_0^{cap} − 3` gates are distinct and non-constant (every
   `zero_q[p + 1]` and `first_q[p]` depends on a distinct prefix `q_0, …, q_p`).

2. **Phase-1 automaton transitions (`g_ts + g_st + g_tk` gates) and exact Hamming-sphere antipodal symmetry:**
   While `zero_q[p] = 1` (`p < p_0^{cap}`), `u_E[0..p − 1]` is deterministic (`u_E[i] = 1 − E_i`) with weight
   `w_zero = p − |E ∩ [p]|`. If `q_p = 1` (`first_q[p] = 1`), `p = p_0(q)` so `u_E[p] = 0` and the automaton enters
   post-`p_0` state `st_pos[w_zero]`. Once post-`p_0`, `u_E[p] = ¬q_p` if `p − 1 ∉ E` and `q_p` if `p − 1 ∈ E`.
   Because `p_0^{cap} = k + r`, at `p = p_0^{cap}` every prefix has `w_zero ≥ (k + r) − r = k`, so `zero_q[p_0^{cap}]`
   never enters any `j < k` at `p ≥ p_0^{cap}`, and for `p > p_0^{cap}` the automaton tracks unshifted `e = p − 1`.
   - *Exact antipodal CSE theorem:* For any prefix `E` of length `L` on post-`p_0` coordinates (`L = p − 1` for
     `take_pos/skip_pos` at step `p`, `L = p` for `st_pos` after step `p`), `st_pos(E, j)` is the exact indicator
     that `|u_E[0..L − 1]| = j` on the event `seen[L − 1] = 1` (a Hamming sphere of radius `j` centered at `~E` on
     the `L` active bits). Replacing `E` by its bitwise complement `~E` swaps `u_E` with `~u_E`, mapping `j` to
     `L − j`, so `st_pos(~E, j) = st_pos(E, L − j)` identically as Boolean functions whenever BOTH `|E| ≤ r` and
     `|~E| ≤ r` — which occurs for **exact** count `P_anti(L, r) = (1/2) Σ_{w=max(0, L − r)}^{min(L, r)} C(L, w)`
     unordered pairs `{E, ~E}` (and `0` pairs for all `L > 2r`). No two non-antipodal centers `E_1, E_2` define the
     same Hamming sphere on `{0, 1}^L`, so **zero** other CSE collisions exist in `take_pos/skip_pos`, `st_pos`,
     or `tk` merges (`p = 1, 2, 3` handle the small-depth boundary where `st_pos` starts at `p = 1` with `q_0 ⊕ q_1`,
     giving exact `g_ts`, `g_st`, `g_tk` in `costs.py`).

3. **Phase-2 bit-slice XOR accumulation (`g_A` gates):**
   At each step `p`, `A[j][bit]` XORs `tk_p(j)` whenever bit `bit` of `C(p, j + 1)` is `1`. Since `C(p, j + 1) = 0`
   for `p ≤ j`, accumulation starts at `p = j + 1` for every `j ∈ {0, …, k − 1}`. Because the events `{tk_p(j)}_p`
   are pairwise mutually exclusive for fixed `(E, j)` (at most one `p` is the `(j + 1)`-th one-bit of `u_E`), two
   bit-slices `A[j][bit_1]` and `A[j][bit_2]` collide in `Circuit.memo` iff they have the exact same cumulative
   position mask `nm = pm | (1 << p)` (tracked by `seen_prefixes`). For each new gate `nm` at step `p`:
   - If `p ≥ p_0^{cap}`, there are `V(p, r)` distinct `E`-prefixes of length `p` (each with a unique `tk_p(j)`
     since `tk_p(j)` depends on `j` ones in `u_E` rather than its complement, breaking antipodal symmetry whenever
     `j ≠ p − j`, and `p ≥ p_0^{cap} ≥ 2r` has at most `P_anti(2r, r)` at `p = 2r` where `tk_p(j)` differs in `q_p`
     polarity between `ep = 0` and `ep = 1`).
   - If `p < p_0^{cap}`, `V(p, r)` prefixes share `take_pos[j]`, and the `C(p, p − j)` prefixes with `w_zero = j`
     and `e_wt = p − j < r` branch into two distinct `tk` wires (`ep = 0` XORs `zero_q[p + 1]`, `ep = 1` does not),
     contributing `V(p, r) + [0 ≤ p − j < r]·C(p, p − j)` distinct gates per `new_g`.

4. **Phase-3 exact leaf-local Colex adder (`V(m − 1, r)·G_adder(m, k)` — universal across all `D + r ≤ m ≤ 2D`):**
   At the end of `p = m − 1`, each of the `V(m − 1, r)` leaves `E` holds `st_final[0..k − 1]` (`st_final[j] = [|u_E| = j]`)
   and `A[0..k − 1]`. `_emit_colex_leaf_adder(c, m, k, st_final, A, bounds_cache)` builds
   `B_0(s') = V(m, k − 1) ⊕ ⊕_{j=0}^{k − 1} (st_final[j] ∧ (V(m, k − 1) ⊕ V(m, j − 1)))` using a **leaf-local**
   XOR table `b0_memo` (completely separate from global `c.memo`), and then adds `A[0], A[1], …, A[k − 1]` sequentially
   using a **non-memoizing, non-folding** gate emitter `_make_raw_lgate(c)` (which only propagates static `ZERO_L`/`ONE_L`
   constants and NEVER consults global `c.memo` or folds `wa == wb` / same-parent pairs) guided by the **exact
   `E`-independent colex bit-bounds** `_colex_bit_bounds(m, k, j, bit)`:
   - *Soundness of `_colex_bit_bounds(m, k, j, bit)`:* After adding `B_0(s')` and `A[0], …, A[j − 1]`, for any
     fixed `s' > j` and `p_j ∈ [j, m − (s' − j)]`, the earlier indices `0 ≤ p_0 < … < p_{j − 1} < p_j` range over
     ALL `j`-subsets of `[p_j]`. By the colex bijection theorem, `Σ_{t < j} C(p_t, t + 1)` covers the **exact
     contiguous integer interval `[0, C(p_j, j) − 1]`**, so the partial sum `cur` ranges over
     `[V(m, s' − 1), V(m, s' − 1) + C(p_j, j) − 1]` (and for `s' ≤ j`, `A[j] = 0` while `cur` ranges over
     `[V(m, s' − 1), V(m, s') − 1]`). Checking `can_both_1`, `u1_imp_u2`, `u2_imp_u1`, `can_cout`, `cin_imp`, and
     `cin_disj` across these exact intervals is 100% sound over ALL `2^m` inputs and completely independent of `E`!
   - *Universal exactness proof for ALL `D + r ≤ m ≤ 2D`:*
     - **(a) Non-constancy and pairwise distinctness of `st_final[0..k − 1](E)`:** On `{q_0 = 1}`, `p_0(q) = 0`, so
       `u_E(q)_0 = 0` and `(u_E(q)_1, …, u_E(q)_{m − 1}) = (~q_1, …, ~q_{m − 1}) ⊕ E` ranges surjectively over ALL
       `{0, 1}^{m − 1}`. Because `m − 1 ≥ D + r − 1 ≥ k + 2r − 1 ≥ k`, every weight `0 ≤ j ≤ k − 1` is attained, so
       the `k` indicators `st_final[0](E), …, st_final[k − 1](E)` are non-constant (`∉ {ZERO_L, ONE_L}`) and
       mutually exclusive (hence pairwise distinct modulo complement) for EVERY leaf `E`. Thus `b0_memo` executes
       the identical sequence of insertions as `G_adder_colex(m, k)` on fresh symbolic inputs.
     - **(b) Exact `ZERO_L`-support of `A[j][bit](E)`:** On `{q_0 = 1}`, `u_E[1..m − 1]` covers all `{0, 1}^{m − 1}`,
       so every `p ≥ j + 1 ≥ 1` has a non-empty witness where `u_E[p] = 1` and `|u_E[0..p − 1]| = j`. Hence
       `A[j][bit](E) = ZERO_L` iff `∀ p ∈ {j + 1, …, m − 1}, ((C(p, j + 1) >> bit) & 1) = 0`, and is a non-constant
       wire otherwise — matching the exact `ZERO_L` pattern of `A_s[j][bit]` in `G_adder_colex(m, k)`.
     - **(c) Non-negated polarities (`ng = 0`) of `st_final[j](E)` and `A[j][bit](E)`:** Every `st_pos`, `take_pos`,
       `skip_pos`, `a_map`, and `b_map` wire is produced by a gate whose truth table has bit `0` equal to `0` (`ng = 0`
       inductively on `p`). Whenever `comb(p, j + 1) > 0` (`p ≥ j + 1 ≥ 1`), `{0, …, min(p − 1, k − 1)} ⊆ st_pos`,
       so `j ∈ take_pos` always holds and `zero_q[p + 1]` only enters a two-term `tk` built with `allow_neg_out = (p == 1)`:
       for `p ≥ 2` this forces `ng = 0`, while for `p = 1` (`j = 0`, `comb(1, 1) = 1`, bit `0` only) `A[0][0]` is
       subsequently XORed with `p = 3` (`m − 1 ≥ 6`, `comb(3, 1) = 3`) using `allow_neg_out = False`. Thus every
       `st_final[j](E)` and every non-`ZERO_L` `A[j][bit](E)` has exact polarity `ng = 0`, matching `G_adder_colex(m, k)`
       identically.
     - **(d) Zero cross-leaf/cross-phase sharing, zero folding, and 100% reachability:** Because `b0_memo` is freshly
       allocated per leaf and `_make_raw_lgate` never consults global `c.memo` and never folds `wa == wb` or
       same-parent pairs (even on `A`-only sum gates such as bit `0` of `(8, 5)`), every non-`ZERO_L` call to `rlgate`
       with `table ∈ {XOR, AND_NOT, AND}` appends exactly one new gate depending on both inputs. By structural
       induction on `(j, bit)`, every gate in `b0_memo` feeds `B_0[bit]` into stage `j = 0`, every `s12` feeds
       `out[bit]`, every `c12`/`c3`/`carry` (only emitted when `bit < new_w − 1` and `can_cout`) feeds `out[bit + 1]`,
       and every `out[bit]` feeds stage `j + 1` or `addr_w[bit]`. Hence **100% of Phase-3 gates are reachable** and
       every leaf `E` emits **identically `G_adder(m, k)`** gates across the entire range `D + r ≤ m ≤ 2D`. Moreover,
       since `m − 1 ≥ 3r > 2r`, `P_anti(m − 1, r) = 0`, so all leaves are distinct.

Summing Phases 1–3 gives exact `GA_zo(m, D) = g_zq + g_ts + g_st + g_tk + g_A + V(m − 1, r)·G_adder(m, k)`.
Verified with **`DIFF == 0`, `dead == 0`, and singleton per-leaf Phase-3 count `{G_adder(m, k)}`** across ALL **10**
small cases `(7,5), (8,5), (9,5), (10,5), (10,7), (11,7), (12,7), (13,7), (14,7), (13,9)` (covering both boundaries
`m = D + r` and `m = 2D`), standalone `_emit_colex_leaf_adder` functional exactness across all `2^m` inputs on
`(7,5), (8,5), (9,5), (10,7)`, `0` negated/raw output bits across all `99` pairs `(m, D)` for `D = 5..25`, and
**`total_odc_removable == 0`** under `odc_scan.py` on `(7, 5)` and `(8, 5)`.

### 4.3 Client Query: `G_Q = U(m, k) + m` (Coin-Free Procedure-Defined `U(m, k)`)

The query circuit `build_zo_query(m, D)` decomposes into two strictly disjoint stages:
1. **Coin-free complement unranking `build_unrank_circuit(m, k)` (exact procedure-defined count `U(m, k)`):**
   takes ONLY the `⌈log_2 C(m, k)⌉`-bit rank `s` (**zero coins**) and emits non-negated indicator wires
   `v' = 1_{S'} ∈ {0, 1}^m` (`|S'| = k`). Since `m − k = D ≥ 5`, no Rule-5b stay-folding exception ever applies.
2. **Coin masking (`m` gates):** takes `m` uniform coins `z_0, …, z_{m − 1}` and computes `q_{2, p} = XNOR(z_p, v'_p)`
   for each `p ∈ [m]`. Since each `z_p` enters ONLY gate `q_{2, p}`, these `m` gates are strictly disjoint from
   `build_unrank_circuit(m, k)` and from each other, while `q_1 = z` is pure wiring, giving exact `G_Q = U(m, k) + m`.

**Uniform structural colex unranking `build_unrank(c, s, m, k)` and whole-range simulation invariants (I1)–(I3).**
Keep physical one-hot state flags `τ_1, …, τ_k` (`τ_k = 1` initially; `t = 0` is absorbing and compile-time only)
and a residual bus `s` on `⌈log_2 C(m, k)⌉` wires using signed literals `(wire, polarity)`. At compile time track,
for each reachable true remaining count `t* ∈ {0, …, k}`, a merged interval union `I_{t*}` (collapsing to its hull
when `len > IV_CAP = 8`; block splits collapse when `ke − k > BLOCK_CAP = 4`) and a pending Rule-4b shift set
`P_{t*}`. At step `p = m − 1` down to `0`:
- Trim `s` to `b_p = ⌈log_2 max_{t ∈ T} C(p + 1, t)⌉` wires and reduce each `I_{t*}` mod `2^{b_p}`.
- For each active `t ≥ 1`: compare `s[:w_t]` against `C(p, t)` via carry chain of `s[:w_t] + (2^{w_t + 1} − C(p, t))`,
  applying Rule 3 (cap-prefix carry skip when `j ≥ r_t`, `P_t = ∅`, `k_j = 1`, bit `j` of `C(p, t)` is `0`, and
  `(C(p, t) & ¬(2^{j+1} − 1)) | 2^j ≥ C(p + 1, t)`).
- Apply Rule 5 (guard omission `ι_t = c_{w_t}` iff for every `t' ∈ dom(I) \ {t}` either
  `max_{x ∈ I_{t'} mod 2^{w_t}} (x & ¬M_skip) < C(p, t)` or `t = 1, t' ≥ 1` with `C(p, t') = 0` or
  `C(p, t') ≤ C(p, 1) ∧ w_{t'} ≥ w_1`), emit `v'_p = ∨_t ι_t` (`allow_neg_out = False` on final OR), and update
  `τ'_t = (τ_t ∧ ¬ι_t) ∨ ι_{t+1}`.
- Apply Rule 1 (skip residual update for `t = 1`), Rule 2 (update only bits `j < min(b_{p − 1}, w_t, r_t)`), and
  Rule 4 / 4b (verified multi-step forced-take carry-delta folding).

*Whole-range downward induction on `p = m − 1, …, 0`:* For every valid rank `s_0 ∈ [0, C(m, k))` with greedy state
`(t*, r*)` at step `p` and bus value `s_bus = int(s[:b_p])`:
- **(I1):** `τ_t = [t* = t]` strictly for all `t ∈ T`.
- **(I2):** If `t* ≥ 1`, `s_bus mod 2^{w_{t*}} = r* + δ`, where `δ = 0` or `δ = 2^j` (`j ∈ P_{t*}`) satisfying the
  forced-take chain contract (`C(p − u, t* − u) ≤ r*_u < 2^j` until `t* − u = 1` or `r_{t* − u} ≤ j`).
- **(I3):** `t* ∈ dom(I)` and `s_bus ∈ I_{t*}`.

*Proof of induction.*
- *Base (`p = m − 1`):* `t* = k`, `r* = s_0 ∈ [0, C(m, k))`, `τ_k = 1`, `s_bus = s_0 ∈ I_k`, `δ = 0`, `P_k = ∅`. Thus (I1)–(I3) hold.
- *Step `p` comparisons & guard omission:* When `t* ≥ 1`, `c_{w_{t*}} = [r* ≥ C(p, t*)]`: exact under Rule 3 because
  `P_{t*} = ∅ ⇒ δ = 0`, and any `r* < C(p + 1, t*)` with higher bits matching `C(p, t*)` cannot have bit `j` set
  (since `(C(p, t*) & ¬(2^{j+1} − 1)) | 2^j ≥ C(p + 1, t*)`), so forcing `c_{j+1} = c_j` preserves `[r* ≥ C(p, t*)]`;
  exact under `δ = 2^j` because Rule 3 is disabled and the forced-take contract guarantees `C(p, t*) ≤ r* < 2^j`, so
  `r* + 2^j ≥ C(p, t*)` and `r* + 2^j < 2^{j+1} ≤ 2^{w_{t*}}` (no wraparound mod `2^{w_{t*}}`). For every active
  `t ≠ t*`, (I3) gives `s_bus ∈ I_{t*}`: clause (a) forces `(s_bus mod 2^{w_t}) & ¬M_skip < C(p, t) ⇒ c_{w_t} = 0` so
  `ι_t = 0 = τ_t ∧ c_{w_t}`; clause (b) (`t = 1, t* ≥ 1`) fires `c_{w_1} = 1` only when
  `s_bus mod 2^{w_{t*}} ≥ s_bus mod 2^{w_1} ≥ C(p, 1) ≥ C(p, t*)`, so `ι_{t*} = 1` already sets `v'_p = 1`, while
  `t = 1` writes zero bits of `s` (Rule 1) and leaves `stay_1 = τ_1 ∧ ¬ι_1 = 0` unchanged (since `τ_1 = 0` by (I1)).
  Hence `v'_p = [t* ≥ 1 ∧ r* ≥ C(p, t*)] = [p ∈ S']`, and `ι_t = [t* = t ∧ r* ≥ C(p, t)]` is exact for all `t ≥ 2`.
- *Preservation to `p − 1`:* Exactness of `ι_t` (`t ≥ 2`) and `τ_1 ∧ ¬ι_1 = [t* = 1 ∧ r* < C(p, 1)]` preserves (I1)
  strictly. Only `ι_{t*}` (`t* ≥ 2`) updates `s`. When Rule 4b does not apply to `(t*, j)`, `s_j ⊕ (c_j ⊕ k_j)` is the
  exact bit `j` of `(s_bus − C(p, t*)) mod 2^{r_{t*}}`. When Rule 4b fires at `(p, t*, j)`, if `c_j = 1` then replacing
  `c_j ⊕ k_j` by `1 − k_j` is algebraically exact (`δ' = 0`); if `c_j = 0`, then `r* ∈ [s_min, min(C(p + 1, t*) − 1, s_min + low − 1)]`,
  so `y = r* − C(p, t*) ∈ [y_min, y_max]` has `y < 2^j` (bit `j` of `y` is `0`), flipping bit `j` adds exactly `+2^j`
  (setting `δ' = 2^j`, `j ∈ P_{t* − 1}`), and the verified chain ensures `C(p − u, t* − u) ≤ r*_u < 2^j` holds at every
  subsequent step until `t* − u = 1` (absorbed into `t* = 0`) or `r_{t* − u} ≤ j` (truncated away by Rule 2). When
  entering step `p` with existing `δ = 2^{j_1}` (`j_1 ∈ P_{t*}`), the eligibility guard prevents any conflicting second
  shift: if `j_1 ≥ r_{t*}`, bit `j_1` lies above the updated low `r_{t*}` bits so subtracting `C(p, t*)` on bits `< r_{t*}`
  with `r* < 2^{j_1}` leaves `s_bus mod 2^{r_{t*}} = r* − C(p, t*)` (`δ' = 0`); if `j_1 < r_{t*}`, subtracting `C(p, t*)`
  on `[0, r_{t*})` with `r* < 2^{j_1}` preserves `δ' = 2^{j_1}` (and if `j_1 = j` with `k_j = 1`, `c_j = 1` identically
  so omitting the flip is exact). Thus (I2) is preserved. Finally, every true transition (`t* = 0` staying or receiving
  `t* = 1`; `t* = t` staying with `δ = 0, s_bus mod 2^{w_t} < C(p, t)`; `t* = t + 1` taking `p` on `[C(p, t + 1), hi_cap]`)
  is soundly over-approximated by `_sub_top` / `_shift_blk` (which subtracts `C(p, t + 1)` mod `2^{r_{t+1}}`, preserves
  high bits `≥ r_{t+1}`, and unions `+2^{sj}` for every `sj ∈ shifts_in` — note `|shifts_in| ≤ 1` since Rule 4b
  only fires at `j = r_t − 1`, as `j ≤ r_t − 2 ⇒ s_min + 2^j ≤ C(p, t) + 2^{r_t − 1} − 1 < C(p, t) + C(p, t − 1) = C(p + 1, t)`,
  and `y < 2^j ⇒ y + 2^j < 2^{r_t} = step_r` never wraps mod `step_r`), followed by monotone hull merges
  `split_blocks_c` / `merge_iv_c` and mod `2^{b_{p − 1}}` reduction, preserving (I3). ∎

**Exact `U(m, k)` and `G_Q = U(m, k) + m` for all 5 listed `ZO` native points:**

| `(m, D)` | `k = m − D` | `U(m, k)` | `G_Q` | `G_adder(m, k)` | `GA_zo(m, D)` |
|---|---:|---:|---:|---:|---:|
| `(35, 21)` | `14` | `9,852` | `9,887` | `1,611` | `453,909,942,630` |
| `(34, 19)` | `15` | `9,184` | `9,218` | `1,776` | `141,322,237,106` |
| `(36, 21)` | `15` | `10,829` | `10,865` | `1,830` | `708,918,694,600` |
| `(33, 19)` | `14` | `8,377` | `8,410` | `1,545` | `91,999,650,585` |
| `(31, 19)` | `12` | `6,685` | `6,716` | `1,196` | `37,999,885,151` |

**Exhaustive §8.5 verification and 100% branch coverage (`16/16` branches, `missing = []`):**
`costs.small_case_test()` exhaustively evaluates `build_unrank_circuit(m, k)` on **100% of all valid inputs**
across 10 small cases `(7,2), (8,3), (9,4), (10,5), (10,3), (11,4), (12,5), (13,6), (17,8), (21,10)` (`380,439`
inputs), verifies strict step-by-step invariants (I1)–(I3) on `(7,2), (8,3), (9,4), (10,3)`, verifies exact
`G_Q = U(m, k) + m` on all 5 target `ZO_PARAMS`, and confirms **16/16** rule-level branches fired by `ZO_PARAMS`:

| Construction branch | Exhaustive small firings | `ZO_PARAMS` firings | Exhaustive `(m, k)` cases firing it |
|---|---:|---:|---|
| `block_hull_collapse` | `2` | `592` | `(21,10)`×2 |
| `carry_kb0` | `1,160` | `9,761` | `(7,2)`×13, `(8,3)`×22, `(9,4)`×31, `(10,5)`×46 |
| `carry_kb1` | `1,162` | `9,155` | `(7,2)`×15, `(8,3)`×29, `(9,4)`×47, `(10,5)`×61 |
| `const_zero` | `50` | `70` | `(7,2)`×2, `(8,3)`×3, `(9,4)`×4, `(10,5)`×5 |
| `iv_hull_collapse` | `1` | `22` | `(21,10)`×1 |
| `rule1_skip_t1` | `68` | `99` | `(7,2)`×5, `(8,3)`×5, `(9,4)`×5, `(10,5)`×5 |
| `rule2_trim_rem_w` | `310` | `1,289` | `(7,2)`×5, `(8,3)`×10, `(9,4)`×15, `(10,5)`×20 |
| `rule3_cap_prefix_skip` | `21` | `162` | `(7,2)`×1, `(8,3)`×1, `(9,4)`×1, `(10,5)`×1 |
| `rule4_normal_kb0` | `935` | `8,763` | `(7,2)`×5, `(8,3)`×11, `(9,4)`×18, `(10,5)`×33 |
| `rule4_normal_kb1` | `848` | `8,004` | `(7,2)`×6, `(8,3)`×16, `(9,4)`×31, `(10,5)`×42 |
| `rule4b_1step_kb0` | `18` | `123` | `(8,3)`×1, `(9,4)`×2, `(10,5)`×2, `(10,3)`×1 |
| `rule4b_1step_kb1` | `24` | `106` | `(8,3)`×1, `(9,4)`×1, `(10,5)`×2, `(10,3)`×1 |
| `rule4b_multistep_kb1` | `7` | `56` | `(13,6)`×1, `(17,8)`×2, `(21,10)`×4 |
| `rule4b_pend_skip` | `18` | `232` | `(13,6)`×2, `(17,8)`×4, `(21,10)`×12 |
| `rule5_guarded` | `363` | `1,383` | `(7,2)`×7, `(8,3)`×13, `(9,4)`×18, `(10,5)`×23 |
| `rule5_unguarded` | `15` | `5` | `(7,2)`×3, `(8,3)`×2, `(9,4)`×2, `(10,5)`×2 |

### 4.4 Client Reconstruct: `G_R = G_{β,zo}(m, D) + w·(4·V(m − 1, r) − 1) + 3·(w − 1)`

Given client state `(q_1, v', q_2, c)` and answers `a_1, a_2`, `build_zo_reconstruct` has three disjoint stages:

1. **Joint two-server scalar coefficients `β̃_1(E), β̃_2(E)` (`G_{β,zo}(m, D)` gates):**
   Built by `add_zo_drop_p0_betas_both(c, q1, vp, q2, m, D)` in four sub-stages matching Lemmas 5 and 6:
   - **(a) Complement-input `DROP-p0` subcircuit (`G_β^{drop}(m, D)` gates):**
     - *Cross-server shared (`p_0^{cap} + (m − r + 1) + (2m − 2) + r` gates):* `dv_e = v'_e ⊕ v'_{e+1}` (`p_0^{cap}`),
       `q1_{pref} = ⊕_{p=0}^{m − r} q_{1, p}` (`m − r` gates, saving intermediate `q1_{pref, mr1} = ⊕_{p=0}^{m − r − 1} q_{1, p}`
       at `p = p_0^{cap}` with `0` extra gates) plus `q1_{par} = q1_{pref} ⊕ parQ_1(E_{tail})` (`1` gate),
       `g_{par} = XNOR(v'_0, q_{1, 1} ∨ ¬v'_1) ⊕ ⊕_{p=2}^{m − 1} (q_{1, p} ∨ ¬v'_p)` (`2m − 2` gates), and
       `tail_nvq_qq[e] = v'_{e+1} ∧ q_{1, e+1}` for `e ∈ T = {p_0^{cap}, …, m − 2}` (`r` gates, identical on both
       servers since `v'_{e+1} = 1 ⇒ q_{2, e+1} = q_{1, e+1}`).
     - *Per-server base (`4·p_0^{cap} + 3·v_{p_0}^{last}` gates each):* `seen_p` (`p_0^{cap} − 1`), `ṽ_{p_0}`
       (`3·v_{p_0}^{last}`), `q'_e = seen_e ∧ q_{e+1}` for `e < p_0^{cap}` (`p_0^{cap}`),
       `v'_e = XNOR(v'_e, seen_e ∧ dv_e)` for `e < p_0^{cap}` (`2·p_0^{cap}`; for `e ∈ T`, `(v'_{e+1}, 1)` is absorbed
       into consuming gates), and `g_{bit} = (¬ṽ_{p_0}) ∨ g_{par}` (`1` gate).
     - *Per-server subset body (`2·body_common + 2·parq_0 − parq_{skip} − (2^r − 1 − r) − (r + 1)` gates):*
       `allS[E]` (`V(m − 1, r) − m` per server minus `2^r − 1 − r` shared tail CSE gates `E ⊆ T`);
       `u_1[{e}]` (`p_0^{cap} + m − 1` per server, reusing `tail_nvq_qq` on `T`) and `u_1[E]` (`3·(V(m − 1, r) − m)`);
       `parQ[E]` (`2 ≤ s ≤ r`, `E ⊆ [h_s]`: `parq_0` on server 1, `parq_0 − parq_{skip}` on server 2 omitting pure
       tail `E ⊆ T` where `parQ_2(E) = (|E| mod 2) ⊕ parQ_1(E)` under `allS[E] = 1`);
       `β_j^{drop}(E)`: `0` (`s = 0`), `2·(V(m − 1, r − 2) − 1)` (`1 ≤ s ≤ r − 2`), `4·C(m − 1, r − 1)` (`s = r − 1`,
       saving `1` gate on server 1 at `E_{tail}` via `q1_{pref}` and `r` gates on server 2 on all `r` tail `(r − 1)`-subsets
       via `q1_{pref}` or `s0_padj_tail[E]` with exact polarity flip when `r` is odd, since
       `(|q_2| + (r − 1) + parQ_2(E)) − (|q_1| + (r − 1) + parQ_1(E)) ≡ 1 + (r − 1) = r (mod 2)`!), and
       `3·C(m − 1, r)` (`s = r`, using `s0_parq_full` with exact `r mod 2` polarity at `E_{full}` on server 2).
   - **(b) Shared threshold popcount DP (`2·g_{thresh}(m, D) − 2·p_0^{cap}` new gates):**
     For each server `j`, `_add_threshold_popcount_opt(c, q_j, D − r, hi_pop, override)` computes `dp_j[i, t] = 1[|q_{j, 0..i − 1}| ≥ t]`
     for `i = 1, …, m` and `t ∈ [max(1, (D − r) − (m − i)), min(i, hi_pop)]`. Critically,
     `i_{last, t=1} = m − (D − r) + 1 = m − r = p_0^{cap} + 1` holds **universally** for all `(m, D)`!
     - *Row `t = 1` (`0` new gates):* For `2 ≤ i ≤ p_0^{cap}`, `dp_j[i, 1] = seen_{j, i − 1}` (already built in (a)).
       At `i = p_0^{cap} + 1 = m − r`, `dp_j[m − r, 1]` affects `ge_j[r + 1]` ONLY when `|q_{j, 0..m − r − 1}| ≤ 1`
       and all `r` tail bits `q_{j, m − r..m − 1}` equal `1`; under `|q_{j, 0..m − r − 1}| ≤ 1`,
       `1[|q_{j, 0..m − r − 1}| ≥ 1] = |q_{j, 0..m − r − 1}| mod 2`, reusing `q1_{pref, mr1}` (server 1) and
       `q1_{par} ⊕ (1 − (r mod 2))` (server 2, since `|q_2| ≡ |q_1| + 1 (mod 2)` and the `r` tail bits are all `1`)
       with `0` new gates!
     - *Row `t = 2`, `2 ≤ i ≤ p_0^{cap} + 1` (`p_0^{cap}` AND gates saved per server):* `dp_j[i − 1, 1] ∧ q_{j, i − 1}`
       equals `seen_{j, i − 2} ∧ q_{j, i − 1} = q'_{j, i − 2}` (already built in (a)), saving `2·p_0^{cap}` total.
     - All remaining cells `(i, t)` (`t ≥ 2`) emit `1` AND when `t = i` and `2` gates (`AND + OR`) when `2 ≤ t < i`,
       totaling `2·g_{thresh}(m, D) − 2·p_0^{cap}` new gates across both servers.
   - **(c) Subset `q'`-threshold counters (`2·g_{gecnt}(m, D)` new gates):**
     `s = 1`: `q'_{j, e}` (`0` gates); prefix subsets `E = {0, …, s − 1}` (`2 ≤ s ≤ r`): by Lemma 6(4),
     `ge_cnt_j(E, u) = dp_j[s + 1, u + 1]` (`0` gates, always in table since `s + 1 ≤ r + 1 ≤ hi_pop`);
     non-prefix `s = 2`: `C(m − 1, 2) − 1` ORs plus `[r ≥ 3]·(C(m − 2, 2) − 1)` ANDs;
     non-prefix `3 ≤ s ≤ r`: `2s − 2` gates each.
   - **(d) Threshold selectors and final ANDs (`2·g_{comb}(m, D) + new_par_0 + new_par_1` new gates):**
     Direct evaluation of Lemma 6(2)–(3) plus final `β̃_j(E) = β_j^{drop}(E) ∧ ge_E`, reusing `parQ_j(E)` at `s = 2`
     whenever `E ∈ parQ_j` (emitting only `new_par_0` and `new_par_1` new XORs).

   All remaining gate input wire pairs across (a)–(d) are pairwise disjoint (verified with `DIFF == 0` and `dead == 0`
   across all 9 small cases `(7,5)..(14,7)` and `total_odc_removable == 0` on `(7,5)` and `(8,5)`).
2. **Bitwise accumulator (`w·(4·V(m − 1, r) − 1)` gates):** `(a_{1, E}[cp] ∧ β̃_1(E)) ⊕ (a_{2, E}[cp] ∧ β̃_2(E))`
   XORed across all `B = V(m − 1, r)` terms for each `cp ∈ [w]` independently.
3. **Copy selection (`3·(w − 1)` gates):** canonical `M(w, 1)` multiplexer tree selecting bit `c ∈ [w]`.

---

## 5. Self-Contained Proofs of Theorems B & C (`P1(b)`, `P3(b)`, `PSmix(b_3, b_1)`)

### 5.1 Theorem B: Block-Parallel Half-DB `P1(b)` and `k = 3` Parity-Split `P3(b)` (`b ≥ 1`, `w = 32768`)

**`P1(b)` (`n_0 = 2·b·w`, `M = b·w`):**
Index `i ∈ [2M]` splits via LSB wiring into `h = i mod 2 ∈ {0, 1}` and `pos = ⌊i / 2⌋ ∈ [M]` (`0` gates). Server 1
stores the `M` even-indexed bits (`b` aligned 4 KiB blocks, `S_1 = M`, `G_{P,1} = 0`); Server 2 stores the `M`
odd-indexed bits (`S_2 = M`, `G_{P,2} = 0`). Query sends empty strings (`C_q = 0`, `G_Q = 0`). Each server reads
and sends its `b` blocks (`R = B = b`, `U = C_a = M`, `G_A = 0`). Reconstruct interleaves `a_1, a_2` into `2M`
wires and runs canonical `M(2M, 1)` (`G_R = 3·(2M − 1)` gates, `0` ODC). Correctness and privacy are perfect.

**`P3(b)` (`n_0 = 6·b·w`, `M = b·w`, `w = 2^{15}`):**
- **Index decomposition & bounded divider `build_div3_bounded` (`G_div3(b)` gates):**
  Index `i ∈ [6M]` splits by wiring into `i_low = i mod w` (`15` bits), `h = ⌊i / w⌋ mod 2` (`1` bit), and
  `x = ⌊i / (2w)⌋ ∈ [0, 3b)` (`l_b = ⌈log_2(3b)⌉` bits; `w_b = ⌈log_2 b⌉` bits for quotient `blk = ⌊x / 3⌋ ∈ [b]`
  and `2` bits for remainder `r_rem = x mod 3 ∈ {0, 1, 2}`).
  - If `b = 1`, `x ∈ {0, 1, 2}` is already `r_rem` and `blk` is empty: `G_div3(1) = 0` gates.
  - If `b ≥ 2` and `l_b = w_b + 1` (`3b ≤ 2^{w_b + 1}`), the top 2 bits of `x` can equal `3`, and canonical
    `divmod_constant(x, 3)` uses `5·w_b − 2` gates (`3` gates on top step + `5` gates per remaining `w_b − 1` step).
  - If `b ≥ 2` and `l_b = w_b + 2` (`2^{w_b + 1} < 3b ≤ 3·2^{w_b}`), on EVERY valid input `x < 3b ≤ 3·2^{w_b}` the
    top 2 bits `(x_{l_b − 2}, x_{l_b − 1})` lie in `{0, 1, 2}` (never `3`!). Thus we initialize remainder
    `r = (x_{l_b − 2}, x_{l_b − 1}) ∈ {0, 1, 2}` with `0` gates and run `w_b` restoring steps `j = w_b − 1, …, 0`:
    given `a = x_j` and `(b_0, b_1) ∈ {(0, 0), (1, 0), (0, 1)}` (`xv = a + 2·b_0 + 4·b_1 ∈ [0, 5]`),
    `ab_0 = a ∧ b_0`, `ge = b_1 ∨ ab_0 = [xv ≥ 3]`, `nr_0 = a ⊕ ge`. On step 1 (`j = w_b − 1`), whenever
    `3·b ≤ 5·2^{w_b − 1}` we have `x < 5·2^{w_b − 1}`, so the top 3 bits `(b_1, b_0, a)` never equal `(1, 0, 1) = 5`;
    hence `b_1 ∧ a = 0` identically, `ge ∧ a = ab_0`, and `nr_1 = b_0 ⊕ ab_0` (only `4` gates on step 1 -> exact
    `5·w_b − 1` gates!). Otherwise (`3·b > 5·2^{w_b − 1}`) step 1 reaches `xv = 5` and computes `ga = ge ∧ a`,
    `nr_1 = b_0 ⊕ ga` (`5` gates on every step -> exact `5·w_b` gates). Verified `full = True` ODC `== 0` for all
    `b = 1..20`!
- **Data structure & Preprocessing (`S_j = 7M`, `G_{P,j} = 5M`):**
  For each bit position `t = blk·w + i_low ∈ [M]` and half `h ∈ {0, 1}`, label the three database bits
  `X^{(h)}_0 = db[r=1]`, `X^{(h)}_1 = db[r=2]`, `X^{(h)}_2 = db[r=0]`.
  - Server 1 stores `4` odd-parity combinations of Half 0 (`X^{(0)}_2, X^{(0)}_0, X^{(0)}_1, X^{(0)}_0 ⊕ X^{(0)}_1 ⊕ X^{(0)}_2`:
    `2` XORs) in blocks `4·blk + u` (`u ∈ {0, 1, 2, 3}`, `4b` blocks) and `3` nonzero even-parity combinations of
    Half 1 (`X^{(1)}_0 ⊕ X^{(1)}_2, X^{(1)}_1 ⊕ X^{(1)}_2, X^{(1)}_0 ⊕ X^{(1)}_1`: `3` XORs) in blocks
    `4b + 3·blk + v` (`v ∈ {0, 1, 2}`, `3b` blocks).
  - Server 2 stores the opposite halves identically (`4` odd-parity blocks of Half 1, `3` even-parity blocks of Half 0).
  Exact totals: `S_j = 7·b·w = 7M` bits (`7b` contiguous 4 KiB blocks, zero gaps), `G_{P,j} = 5M` XOR gates.
- **Query (`C_{q,j} = 4`, `G_Q = G_div3(b) + 8`):**
  Notice `r_rem = (r_0, r_1) ∈ {(0, 0), (1, 0), (0, 1)}` ALREADY encodes the target mask `e^*` (`00 → X_2, 10 → X_0, 01 → X_1`)
  with `0` decoder gates! Draw `4` uniform coins `z_0, z_1 ∈ {0, 1}^2` and compute `hr = h ∧ r_rem` (`2` ANDs),
  `nhr = (¬h) ∧ r_rem` (`2` ANDNs), `q_1 = (z_0, z_1 ⊕ hr)` (`2` XORs), `q_2 = (z_0 ⊕ nhr, z_1)` (`2` XORs):
  exact `G_Q = G_div3(b) + 8` gates. Both `q_1` and `q_2` are uniform on `{0, 1}^4` independent of `i` (`ε_p = 0`).
- **Answer (`R_j = B_j = 2b`, `U_j = C_{a,j} = 2M`, `G_{A,j} = 2` — ZERO duplication!):**
  Server `j` receives `(u_0, u_1, e_0, e_1) ∈ {0, 1}^4` (odd-half query `u` and even-half query `e`).
  - For the odd half, read node `blk ∈ [b]` uses offset `u = (u_0, u_1)` + hard-wired base `4·blk` (`0` gates).
  - For the even half, the server computes **ONCE** `s_0 = (¬e_0) ∧ e_1`, `s_1 = e_0 ∧ e_1` (`2` gates total, mapping
    `10 → 0, 01 → 1, 11 → 2` and `00 → 0` in-bounds dummy) and fans `(s_0, s_1)` out to all `b` read nodes with
    hard-wired bases `4b + 3·blk` (`0` extra gates!). On every query with `(e_0, e_1) ≠ (0, 0)`, all `2b` blocks
    are strictly distinct (`B_j = R_j = 2b`, `U_j = 2M`).
- **Reconstruct (`G_R = 10M + 1`):**
  Let `a_{1, o}, a_{1, e}, a_{2, e}, a_{2, o} ∈ {0, 1}^M` be the four received `M`-bit strings. Compute `4` scalar
  gates `nz_1 = q_{1, e0} ∨ q_{1, e1}`, `nz_2 = q_{2, e0} ∨ q_{2, e1}`, `c_2 = h ∧ nz_1`, `c_4 = (¬h) ∧ nz_2`.
  For every `t ∈ [M]`, compute `odd_t = MUX(h, a_{1, o}[t], a_{2, o}[t])` (`3` gates), `e_{1, t} = c_2 ∧ a_{1, e}[t]`,
  `e_{2, t} = c_4 ∧ a_{2, e}[t]`, `y_t = (odd_t ⊕ e_{1, t}) ⊕ e_{2, t}` (`7M` gates total). Direct check on all
  `4 × 3 = 12` pairs `(u, e^*)` verifies `y_t = X^{(h)}_{pos}[t]` identically. Finally select bit `q_pos = (i_low, blk)`
  from `y` via canonical `M(M, 1)` (`3·(M − 1)` gates): exact `G_R = 4 + 7M + 3(M − 1) = 10M + 1`.

### 5.2 Theorem C: `PSmix(b_3, b_1) = 1·P3(b_3) ⊕ 1·P1(b_1)` (`b_3 ≥ 1, b_1 ≥ 1`)
Partition `n_mix = n_3 + n_1` bits (`n_3 = 6·b_3·w`, `n_1 = 2·b_1·w`) into a `P3(b_3)` bank on `[0, n_3)` and a
`P1(b_1)` bank on `[n_3, n_mix)`. Run canonical `E(n_mix, n_3)` (`ref_E(n_mix, n_3)` gates) on the `l_mix`-bit
index `i` to produce `is_P1 = [i ≥ n_3]` and `i_P1 = (i − n_3) mod 2^{l_mix}`:
- Feed the low `l_3 = index_width(n_3)` wires of `i` directly to `P3(b_3).Query` (`0` extra `D` gates!). When
  `i < n_3`, `i[:l_3] = i` identically; when `i ≥ n_3`, `P3(b_3)`'s coins `(z_0, z_1)` still make `(q_1, q_2)`
  uniform on `{0, 1}^4` (perfect privacy), `P3(b_3).Answer` reads valid in-bounds blocks for all `16` queries, and
  `M(2, 1)` discards `P3`'s output bit.
- Feed `i_P1[:l_1]` to `P1(b_1).Reconstruct` (`P1.Query` is empty, `0` gates).
- Server `j` stores `P3(b_3)` (`7·b_3` blocks) followed by `P1(b_1)` (`b_1` blocks): `S_j = (7·b_3 + b_1)·w`,
  `R_j = B_j = 2·b_3 + b_1`, `U_j = C_{a,j} = (2·b_3 + b_1)·w`, `G_{A,j} = 2`, `G_{P,j} = 5·b_3·w`, `C_{q,j} = 4`.
- Client gates: `G_Q = G_div3(b_3) + 8 + E(n_mix, 6·b_3·w)`, and `G_R = (10·b_3·w + 1) + 3·(2·b_1·w − 1) + 3 = (10·b_3 + 6·b_1)·w + 1`.
Both components run once with independent coins, giving `ε_c = ε_p = 0` and zero duplicated query-only circuits.

---

## 6. No-Padding Verification (`rules.md` §5) and Local Audit Summary

Every listed native point satisfies all five no-padding rules of `rules.md` §5:
1. **No unused stored bits:** In Theorem A, every block `T[rank_colex(~y)]` (`|y| ≥ D`) depends on `C(|y|, D) ≥ 1`
   database bits and is read at `E = ∅` on query `q = y`. In Theorems B & C, every block of `P3(b)` and `P1(b)` is
   read on uniform queries.
2. **No ignored or duplicate message bits:** Every query bit enters `Answer_j`; every answer block enters
   `Reconstruct` with a distinct non-constant coefficient or MUX leaf.
3. **No removable gates or reads (ODC-verified under `checkers/odc_scan.py`, `total_odc_removable == 0`):**
   - `ZO` Preprocess (`(5, 3)`): **0 removable gates**.
   - `ZO` Answer (`(7, 5)` `923` gates; `(8, 5)` `2,589` gates): **0 removable gates**.
   - `ZO` Unrank (`(7, 2)`, `(8, 3)`, `(9, 4)`, `(10, 3)`): **0 removable gates**.
   - `ZO` Reconstruct betas (`(7, 5)` `2,688` vecs / `648` gates; `(8, 5)` `14,336` vecs / `874` gates): **0 removable gates**.
   - `P3(b)` Preprocess, Query (`b = 1..20`, `G_div3`), Answer (`2` gates), Reconstruct (`21` gates): **0 removable gates**.
   - `P1(b)` Reconstruct (`M(2M, 1)`): **0 removable gates**.
   - Zero duplicated query-only circuits (`P3(b)` has `G_A = 2` for all `b ≥ 1`, `PSmix` has `G_A = 2`).
4. **No static duplicate reads:** In Theorem A, `B_j = R_j = V(m − 1, r)` is attained at `q = 1^m` (§4.2). In
   Theorems B & C, `B_j = R_j = 2b` (or `2·b_3 + b_1`) is attained whenever `e ≠ 00`.
5. **No error-only subcircuits:** `ε_c = ε_p = 0` (perfect).

`python3 submission/costs.py` with `{"mode": "small_case_test"}` executes **`416,440`** exact assertions in ~4.5 s
verifying every formula, invariant (I1)–(I3), `16/16` unranker branch coverage, all 10 Colex Answer cases
`(7,5)..(14,7)` + `(13,9)`, all 9 Reconstruct cases `(7,5)..(14,7)`, `q = 1^m` distinct-block witnesses, end-to-end
two-server PIR for `ZO` (`(7,5), (8,5), (9,5), (10,7)`), `G_div3(1..20)`, `P3(b)`, `P1(b)`, end-to-end `PSmix`, and
coverage/storage bounds of every nominated direct sum. `checkers/depir_point.py` passes (`passed: true`) with exact
match on all five headline scores.

---

## 7. Relation to Published Work

- **Published foundations.** Odd-degree binary finite-difference two-server PIR with 4 KiB block packing follows
  Henzinger and Ragavan (*Two-Server Private Information Retrieval in Sublinear Time and Quasilinear Space*,
  EUROCRYPT 2026) and the challenge's `fd-table-4KiB` baseline; the `k = 1` half-database split follows the
  standard two-server partitioning baseline (`half-db`, Chor–Goldreich–Kushilevitz–Sudan 1995), and balanced
  parity-split storage generalizes linear XOR-coded two-server PIR to 4 KiB aligned records.
- **What is new in this submission.**
  1. **Zero-Omission Colex Euler Coordinate-Drop (`zo-colex-drop-p0-4KiB`, Theorem A):** Prior finite-difference
     constructions store either the full `2^m`-block table (`S / n_0 = 2^m / C(m, D)`) or, only at `m = 2D − 1`,
     the antipodal `2^{m − 1}`-block table (`S / n_0 ≥ 3.46`). Theorem A stores ONLY the `V(m, m − D)` nonzero
     evaluations `{|y| ≥ D}` across the entire family `D + r ≤ m ≤ 2D` (reaching `S / n_0 = 2.2994` at `ZO(35, 21)`),
     introduces the overflow-free truncated colex ranker `rank_colex` whose Phase-3 leaf adder has provably zero
     cross-leaf sharing (`P_anti(m − 1, r) = 0`) and exact contiguous-interval carry pruning (`0` ODC), proves exact
     worst-case `B_j = R_j = V(m − 1, r) ≤ V(m, k)` via the `q = 1^m` witness, and fuses `DROP-p0` with the
     universal `i_{last, t=1} = m − r` threshold-popcount zero-omission reconstruction circuit.
  2. **Zero-Duplication Block-Parallel Parity-Split & Bounded Divider (`P3(b)`, `P1(b)`, `PSmix`, Theorems B & C):**
     Eliminates query-only answer duplication across `b` parallel parity-split blocks (`G_{A,j} = 2` for all `b ≥ 1`
     via hard-wired bank offsets `4b + 3·blk`), introduces the exact `full = True` 0-ODC bounded divider `G_div3(b)`
     (including the step-1 `3b ≤ 5·2^{w_b − 1}` pruning rule), and composes `1·P3(b_3) ⊕ 1·P1(b_1)` into a single
     native `PSmix` bank. Combined with `ZO35D21`, this lowers server work within `S ≤ 2n` to **`15.982T`**
     (`−23.15%` below the prior record and `3.128×` below Half-DB).
