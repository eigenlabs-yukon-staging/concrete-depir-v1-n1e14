# Euler coordinate-drop (DROP-p0) finite-difference two-server PIR with 4 KiB records

> Written against `rules.md` revision 6.4, sections 2 to 8. Building on the odd-degree binary finite-difference
> two-server PIR framework (Henzinger–Ragavan, one 4 KiB record per evaluation point), we apply the mod-2
> homogeneous-degree Euler identity to eliminate a query-dependent coordinate `p_0(q_j)` from every server's
> evaluation ball. This reduces the number of blocks read and returned by each server from `V(m, r)` to
> `V(m − 1, r)` — cutting server work `W`, communication `C`, and client work `L` simultaneously by **11.84%**
> at `n = 10^14` (`m = 41, D = 11`: `W = 24,906,924,174` vs. starter `28,252,241,961`), and by up to **20.43%**
> at tighter storage budgets (`m = 35, D = 15`), while keeping storage `S` and preprocessing `P` unchanged.
> Every cost below is exact for the explicit circuits described. `costs.py` evaluates the cost theorem (§5) and
> lists the 33 native points and the headline `S ≤ 16n` direct sum `4·m30D11 + 5·m33D13` (§6).

Notation. `w = 32768` (one block). `C(a, b)` is a binomial coefficient, zero when `b < 0` or `b > a`.
`V(m, r) = Σ_{s=0..r} C(m, s)`. `[m] = {0, …, m−1}`. For `U ⊆ [m]`, `1_U ∈ {0,1}^m` is its indicator vector,
`supp(y) = {p ∈ [m] : y_p = 1}`, `|y| = |supp(y)|`, and `int(x) = Σ_p x_p 2^p`. All arithmetic on bits is over F₂;
`⊕` is XOR.

## 0. The theorem

**Theorem.** Let `m` and `D` be integers with `D` odd, `3 ≤ D ≤ m/2`, and put `r = (D − 1)/2`,
`p_0^{cap} = m − r − 1`, `v_{p_0}^{last} = m − r − 3`, and `B = V(m − 1, r)`. There is a two-server PIR scheme
for databases of `n0 = w·C(m, D)` bits, with perfect correctness and perfect one-server privacy, whose circuits
have, for each server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `w·2^m` |
| `R_j` (read nodes) | `V(m − 1, r)` |
| `B_j` (distinct blocks read) | `V(m − 1, r)` |
| `U_j` (distinct stored bits used) | `w·V(m − 1, r)` |
| `G_A,j` (answer gates) | `(m − 1) + (2 if r = 1 else 3)·(m − r − 2)` |
| `G_P,j` (preprocessing gates) | `w·Z(m, D)` |
| `C_q,j`, `C_a,j` (message lengths) | `m`, `w·V(m − 1, r)` |

and, for the client,

    G_Q = Q(m, D),
    G_R = G_beta(m, D) + w·(4·V(m − 1, r) − 1) + 3·(w − 1),

where

    Z(m, D) = Σ_{p=0..m−1} Σ_{t=1..min(D, m−p)} C(m−p−1, t−1) · (2^p − V(p, D−t)),

`Q(m, D)` is the number of gates of the query circuit of §4.3 (computed exactly by `costs.py`), and `G_beta(m, D)`
is the exact gate count of the joint two-server scalar reconstruction-coefficient circuit of §4.4:

- For `r = 1` (`D = 3`):
  `G_beta(m, 3) = (p_0^{cap} + m − 1) + 2·(4·p_0^{cap} + 3·v_{p_0}^{last} + 2·(m − 1))`.
- For `r ≥ 2` (`D ≥ 5`):
  `G_beta(m, D) = shared(m, D) + 2·(4·p_0^{cap} + 3·v_{p_0}^{last} + body_common(m, D)) + 2·parq_0(m, D) − parq_{skip}(m, D) − (2^r − 1 − r) − (r + 1)`,

with

    shared(m, D)      = p_0^{cap} + (m − r + 1) + (2m − 2) + r,
    parq_0(m, D)      = Σ_{s=2..r} C(h_s, s),
    parq_{skip}(m, D) = Σ_{s=2..r} C(h_s − p_0^{cap}, s),
    body_common(m, D) = 4·(V(m − 1, r) − m) + (p_0^{cap} + m − 1)
                        + 2·(V(m − 1, r − 2) − 1) + 4·C(m − 1, r − 1) + 3·C(m − 1, r),

where `h_s = m − r + s` for `2 ≤ s ≤ r − 2` and `h_s = m − 1` for `s ∈ {r − 1, r}`.
Hence the scored costs are

    W = w·V(m − 1, r) + G_A,      S = w·2^m,      C = m + w·V(m − 1, r),
    L = Q(m, D) + G_beta(m, D) + w·(4·V(m − 1, r) − 1) + 3·(w − 1),
    P = w·2^m + w·Z(m, D),

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

**Index.** The index `i ∈ [n0]` arrives as `⌈log₂ n0⌉` binary wires. Its low 15 bits are the copy number
`c = i mod w`, and the remaining bits are the rank `s = ⌊i / w⌋ ∈ [C(m, D)]`. Because `w = 2^15`, both are wiring.
The rank names the `s`-th `D`-subset `S ⊆ [m]` in colex order, that is, the unique `S = {c_1 < … < c_D}` with
`s = Σ_{t=1..D} C(c_t, t)`.

**Polynomials.** Write the database as `w` copies. Copy `c` has one coefficient `a^c_T = x_{w·rank(T) + c}` for
each `D`-subset `T ⊆ [m]`, and defines the homogeneous multilinear polynomial

    f_c(y) = ⊕_{|T| = D} a^c_T · Π_{p ∈ T} y_p,    y ∈ {0, 1}^m.

**Stored structure (both servers identical).** For every `y ∈ {0, 1}^m`, block number `int(y)` holds the `w` bits
`f_0(y), …, f_{w−1}(y)`, bit `c` of the block being `f_c(y)`. So `S_j = w·2^m`, and every block is one record.

**Query.** The client computes the membership vector `v = 1_S` from `s`, draws `z` uniformly from `{0, 1}^m`
(`m` fair coins), and sends `q_1 = z` to server 1 and `q_2 = z ⊕ v` to server 2. It keeps `q_1, v, q_2, c` (all
already available as query inputs/outputs with zero extra gates).

**Capped dropped coordinate `p_0(q)` and coordinate compression `σ_q`.** Given any `q ∈ {0, 1}^m`, put
`p_0^{cap} = m − r − 1` and define

    p_0(q) = min {p ∈ {0, …, p_0^{cap}} : q_p = 1}   if (q_0, …, q_{p_0^{cap}}) ≠ 0,
    p_0(q) = p_0^{cap}                                otherwise.

Let `σ_q : [m − 1] → [m] \ {p_0(q)}` be the unique order-preserving bijection: `σ_q(k) = k` for `k < p_0(q)` and
`σ_q(k) = k + 1` for `k ≥ p_0(q)`. Note that for `k ≥ p_0^{cap}`, `σ_q(k) = k + 1` unconditionally.

**Answer.** Server `j` receives `q_j`. For each subset `E ⊆ [m − 1]` with `|E| ≤ r`, in a fixed public order (by
size, then lexicographically), it reads block `int(q_j ⊕ 1_{σ_{q_j}(E)})` and sends it. The answer is these
`B = V(m − 1, r)` blocks in order, `w·V(m − 1, r)` bits.

**Reconstruction.** From `(q_1, v, q_2)`, the client computes binary scalar coefficients
`β_1(E), β_2(E) ∈ {0, 1}` for every `E ⊆ [m − 1]` with `|E| ≤ r` (defined explicitly in Lemma 5 below), accumulates
bitwise over the `w` record positions

    acc = ⊕_{E ⊆ [m − 1], |E| ≤ r} ( (β_1(E) ∧ a_{1, E}) ⊕ (β_2(E) ∧ a_{2, E}) ),

and outputs bit `c` of `acc`.

## 2. Correctness

Fix the database, the index (so `c` and `S`, `|S| = D`), and `z`. Drop the copy index `c` and write `f = f_c`.

**Lemma 1 (Finite-difference identity).** `⊕_{U ⊆ S} f(z ⊕ 1_U) = a_S`.

*Proof.* By linearity over F₂ it suffices to check one monomial `g_T(y) = Π_{p ∈ T} y_p` with `|T| = D`. If some
`p ∈ S \ T`, pairing `U` with `U △ {p}` cancels all terms. Otherwise `S ⊆ T`, so `T = S` (since `|S| = |T| = D`),
and the sum factors as `Π_{p ∈ S} ((z_p ⊕ 0) ⊕ (z_p ⊕ 1)) = 1`. ∎

**Lemma 2 (Half-ball split).** Letting `q_1 = z` and `q_2 = z ⊕ 1_S`,

    a_S = Σ_1 ⊕ Σ_2,    where    Σ_j = ⊕_{F ⊆ S, |F| ≤ r} f(q_j ⊕ 1_F).

*Proof.* For `j = 1`, `F ⊆ S` with `|F| ≤ r` covers every `U = F ⊆ S` of size `≤ r`. For `j = 2`,
`q_2 ⊕ 1_F = z ⊕ 1_{S \ F}` covers every `U = S \ F ⊆ S` of size `D − |F| ≥ D − r = r + 1`. Because
`D = 2r + 1`, every `U ⊆ S` appears exactly once. ∎

**Lemma 3 (Homogeneous-degree Euler identity over F₂).** For every `y' ∈ {0, 1}^m`,

    ⊕_{p ∈ supp(y')} f(y' ⊕ e_p) = (|y'| + 1) · f(y')   (mod 2).

*Proof.* By linearity over F₂, consider one monomial `g_T(y) = Π_{q ∈ T} y_q` with `|T| = D`. If `T ⊈ supp(y')`,
then `T ⊈ supp(y' ⊕ e_p)` for every `p ∈ supp(y')`, so both sides are `0`. If `T ⊆ supp(y')`, then `g_T(y') = 1`,
and `g_T(y' ⊕ e_p) = 1` iff `p ∈ supp(y') \ T`. There are `|y'| − D` such coordinates `p`, and since `D` is odd,
`|y'| − D ≡ |y'| + 1 (mod 2)`. ∎

**Lemma 4 (Coordinate elimination and capped boundary vanishing).** Fix `j ∈ {1, 2}`, write `q = q_j`,
`p_0 = p_0(q)`, `S' = σ_q^{-1}(S \ {p_0})`, and `Q' = σ_q^{-1}(supp(q) \ {p_0})`.
1. If `(q_0, …, q_{p_0^{cap}}) = 0`, then `|q| ≤ r`, so `|q ⊕ 1_F| ≤ 2r < D` and `|q ⊕ 1_{σ_q(E)}| ≤ 2r < D` for
   all `|F|, |E| ≤ r`; hence `Σ_j = 0` and every block `a_{j, E} = 0` identically for every database.
2. If `q_{p_0} = 1` and `p_0 ≥ m − r − 2`, then for every `F ⊆ [m]` with `p_0 ∈ F` and `|F| ≤ r`, bit `p_0` of
   `q ⊕ 1_F` is `0`, at most `m − 1 − p_0 ≤ r + 1` coordinates `> p_0` are `1`, and at most `|F \ {p_0}| ≤ r − 1`
   coordinates `< p_0` are `1`; hence `|q ⊕ 1_F| ≤ 2r < D`, so `f(q ⊕ 1_F) = 0` identically for every database.
3. For every `q` with `q_{p_0} = 1` and every `F ⊆ S` with `p_0 ∈ F` and `|F| ≤ r`, setting `F' = F \ {p_0}` and
   `y' = q ⊕ 1_{F'}` gives `p_0 ∈ supp(y')` and `q ⊕ 1_F = y' ⊕ e_{p_0}`, so Lemma 3 yields

       f(q ⊕ 1_F) = (|y'| + 1) · f(y') ⊕ ⊕_{p ∈ supp(y') \ {p_0}} f(y' ⊕ e_p),

   in which every term has the form `f(q ⊕ 1_{σ_q(E)})` with `E ⊆ [m − 1]` and `|E| ≤ r`.

*Proof.* Immediate from `D = 2r + 1`, `p_0^{cap} = m − r − 1`, the fact that `f(y) = 0` whenever `|y| < D`, and
Lemma 3 applied to `y'`. Note that in (2), because the Euler RHS of (3) is identically equal to `f(q ⊕ 1_F)` for
every database, substituting any bit `ṽ_{p_0} ∈ {0, 1}` for `v_{p_0}` when `p_0 ≥ m − r − 2` adds `0` identically
to `Σ_j`. ∎

**Lemma 5 (Exact closed-form reconstruction coefficients `β_j(E)`).** Let `ṽ_{p_0, j} ∈ {0, 1}` be any bit
satisfying `ṽ_{p_0, j} = v_{p_0(q_j)}` whenever `p_0(q_j) ≤ m − r − 3` (in §4.4 we use
`ṽ_{p_0, j} = (q_{j,0} ∧ v_0) ∨ ⋁_{p=1}^{m−r−4} ((q_{j,p} ∧ ¬seen_{j,p−1}) ∧ v_p) ∨ (¬seen_{j,m−r−4} ∧ v_{m−r−3})`,
which is well-defined because `m ≥ 2D = 4r + 2 ⇒ m − r − 3 ≥ 3r − 1 ≥ 2`). For each `j ∈ {1, 2}` and each
`E ⊆ [m − 1]` with `|E| ≤ r`, define:
- `allS_j(E) = [E ⊆ S'_j]`,
- `u_{1, j}(E) = ṽ_{p_0, j} ∧ [|E \ S'_j| = 1 \text{ and the unique } k^* ∈ E \ S'_j \text{ lies in } Q'_j]`,
- `parQ_j(E) = |E ∩ Q'_j| mod 2`,
- `g_{par} = v_0 ⊕ ⊕_{p=1}^{m−1} (q_{1, p} ∨ v_p)`, and `g_{bit, j} = (¬ṽ_{p_0, j}) ∨ g_{par}`.

Define `β_j(E)` by:
- If `r = 1`:
  - `β_1(∅) = (¬ṽ_{p_0, 1}) ∨ |q_1|`, `β_2(∅) = ¬(ṽ_{p_0, 2} ∧ |q_1|)` (using `|q_2| ≡ |q_1| + 1 (mod 2)`),
  - `β_j({k}) = v'_{j, k} ⊕ (ṽ_{p_0, j} ∧ q'_{j, k})` for each `k ∈ [m − 1]`.
- If `r ≥ 2`:
  - `β_j(∅) = g_{bit, j}`,
  - for `1 ≤ |E| ≤ r − 2`: `β_j(E) = (allS_j(E) ∧ g_{bit, j}) ∨ u_{1, j}(E)`,
  - for `|E| = r − 1`: `β_j(E) = (allS_j(E) ∧ ((¬ṽ_{p_0, j}) ∨ (|q_j| ⊕ (r − 1) ⊕ parQ_j(E)))) ∨ u_{1, j}(E)`,
  - for `|E| = r`: `β_j(E) = (allS_j(E) ∧ ¬(ṽ_{p_0, j} ∧ parQ_j(E))) ∨ u_{1, j}(E)`.

Then for every database, every `S` (`|S| = D`), and every `z ∈ {0, 1}^m`,
`⊕_{|E| ≤ r} β_j(E) f(q_j ⊕ 1_{σ_{q_j}(E)}) = Σ_j`.

*Proof.* By Lemma 4(1), if `(q_{j,0}, …, q_{j, p_0^{cap}}) = 0`, both sides equal `0`. Assume now `q_{j, p_0} = 1`.
By Lemma 4(2)–(3), expanding every `F ⊆ S` with `p_0 ∈ F` (`|F| ≤ r`) via Euler and scaling the expansion by
`ṽ_{p_0, j}` preserves `Σ_j` identically. Write `q = q_j`, `S' = S'_j`, `Q' = Q'_j`, `ṽ = ṽ_{p_0, j}`. If
`ṽ = 0`, only direct terms remain, giving `β_j(E) = allS_j(E)`, which matches every formula above (since
`u_{1, j}(E) = 0` and all multiplier bits `g_{bit, j}, m_{bit}` equal `1` when `ṽ = 0`).

Now assume `ṽ = 1`. A set `E ⊆ [m − 1]` (`|E| ≤ r`) receives mod-2 contributions from:
(i) direct term: `1` iff `E ⊆ S'`;
(ii) diagonal Euler term `F' = E`: `(|q| + |E| + 1) mod 2` iff `E ⊆ S'` and `|E| ≤ r − 1`;
(iii) off-diagonal Euler terms `F' = E \ {k}` (`k ∈ E`): `1` for each `k ∈ E ∩ Q'` with `E \ {k} ⊆ S'`;
(iv) off-diagonal Euler terms `F' = E ∪ {k}` (`k ∉ E`): `1` for each `k ∈ S' \ (E ∪ Q')` when `|E| ≤ r − 2`.

- If `|E \ S'| ≥ 2`, all four contributions vanish, and `allS_j(E) = u_{1, j}(E) = 0`.
- If `|E \ S'| = 1` with `E \ S' = {k^*}`, only (iii) with `k = k^*` can fire, contributing `[k^* ∈ Q'] = u_{1, j}(E)`;
  since `allS_j(E) = 0`, `allS_j(E)` and `u_{1, j}(E)` are disjoint so XOR equals OR.
- If `E ⊆ S'` (`allS_j(E) = 1`, `u_{1, j}(E) = 0`):
  - For `|E| = r`: (i) + (iii) = `1 ⊕ parQ_j(E) = ¬parQ_j(E)`.
  - For `|E| = r − 1`: (i) + (ii) + (iii) = `1 + (|q| + (r − 1) + 1) + parQ_j(E) ≡ |q| + (r − 1) + parQ_j(E) (mod 2)`.
    Since `|q_2| = |q_1 ⊕ 1_S| ≡ |q_1| + D ≡ |q_1| + 1 (mod 2)`, this uses `q1_par ⊕ parQ` or `XNOR(q1_par, parQ)`.
  - For `|E| ≤ r − 2` (when `r ≥ 2`): (i) + (ii) + (iii) + (iv) equals
    `1 + (|q| + |E| + 1) + |E ∩ Q'| + (|S' \ Q'| − (|E| − |E ∩ Q'|)) ≡ |q| + |S' \ Q'| (mod 2)`.
    Because `q_{p_0} = 1`, `S' \ Q' = S \ supp(q)`, so `|q| + |S' \ Q'| = |supp(q) ∪ S|`. Moreover,
    `supp(q_2) ∪ S = (supp(q_1) △ S) ∪ S = supp(q_1) ∪ S`, so `|supp(q_j) ∪ S| mod 2` is identical for both
    servers. Finally, for coordinate `0`, `(q_{1,0}, v_0) = (1, 0)` implies `q_{2,0} = 1` as well, so
    `p_0(q_1) = p_0(q_2) = 0` and `ṽ_{p_0, 1} = ṽ_{p_0, 2} = 0` (meaning `g_{par}` is unused on both servers);
    on all remaining inputs where either `ṽ_{p_0, j} = 1`, `q_{1,0} ∨ v_0 = v_0`. Hence
    `g_{par} = v_0 ⊕ ⊕_{p=1}^{m−1} (q_{1, p} ∨ v_p)` matches `|supp(q_j) ∪ S| mod 2` whenever `ṽ_{p_0, j} = 1`.
  - For `r = 1`: `|E| = 0 = r − 1` gives `β_1(∅) = (¬ṽ_{p_0, 1}) ∨ |q_1|` and `β_2(∅) = ¬(ṽ_{p_0, 2} ∧ |q_1|)`;
    `|E| = 1 = r` gives `1 ⊕ (ṽ ∧ q'_k)` when `v'_k = 1` and `ṽ ∧ q'_k` when `v'_k = 0`, unifying to
    `v'_k ⊕ (ṽ ∧ q'_k)`. ∎

Combining Lemmas 1, 2, and 5 across all `w` copies and selecting bit `c` yields `a^c_S = x_i` identically for
every database, index, and coin string: correctness is perfect.

## 3. Privacy

Server `j`'s view is its structure `DS_j` (a deterministic function of the database) and query `q_j`. The blocks
it reads and sends are deterministic functions of `(DS_j, q_j)`, and servers use no coins. `q_1 = z` is uniform on
`{0, 1}^m`, and for every fixed `v`, `q_2 = z ⊕ v` is uniform on `{0, 1}^m`. Hence each server's view has the exact
same distribution for every database and every pair of indices: privacy is perfect.

## 4. Circuits and exact gate counts

A gate is any function of at most two input bits (cost 1); wires, fan-out, and constants are free (rules §3).
Every circuit below folds constants, eliminates unreachable gates, and uses one uniform structural construction
across all `(m, D)`.

### 4.1 Preprocessing: `G_P,j = w·Z(m, D)`

Identical to the subset zeta transform from the degree-`D` layer: per copy, start from `F(y) = a_y` for `|y| = D`
and `0` otherwise, and for `p = 0, …, m − 1` replace `F(y)` by `F(y) ⊕ F(y ⊕ e_p)` for all `y` with `y_p = 1`.
Counting steps where both inputs are non-constant gives `Z(m, D)` distinct gates per copy and `w·Z(m, D)` across
`w` independent copies. Every block `int(y)` is read on valid queries (for example, `q_j = y` reads `y` via
`E = ∅`), so no stored bit is padding.

### 4.2 Answer: `G_A,j = (m − 1) + (2 if r = 1 else 3)·(m − r − 2)`, `R_j = B_j = V(m − 1, r)`, `U_j = w·V(m − 1, r)`

Server `j` takes `q = q_j` (`m` wires) and outputs the `V(m − 1, r)` read addresses `q ⊕ 1_{σ_q(E)}` for all
`E ⊆ [m − 1]` with `|E| ≤ r`. Put `p_0^{cap} = m − r − 1` (note `p_0^{cap} ≥ 3r + 1 ≥ 4`).
1. **Prefix ORs (`p_0^{cap} − 1` gates):** `seen_0 = q_0`, and `seen_p = seen_{p−1} ∨ q_p` for `p = 1, …, p_0^{cap} − 1`.
   Then `seen_{p−1} = 1 ⇔ p > p_0(q)` for all `1 ≤ p ≤ p_0^{cap}`.
2. **Coordinate cases:** For any `E ⊆ [m − 1]`, coordinate `p ∈ [m]` of `q ⊕ 1_{σ_q(E)}` is flipped iff
   `(p < p_0(q) ∧ p ∈ E)` or `(p > p_0(q) ∧ (p − 1) ∈ E)`. Note that when `p < p_0(q)`, `q_p = 0` and
   `seen_{p−1} = 0`; when `p = p_0(q)`, `q_p = 1` (if `p_0 < p_0^{cap}`) and `seen_{p−1} = 0`; when `p > p_0(q)`,
   `seen_{p−1} = 1`; and when `p > p_0^{cap}`, `p > p_0(q)` holds unconditionally (`p ∈ E` never maps to `p`).
   Consequently, bit `p` of `q ⊕ 1_{σ_q(E)}` depends only on `in_cur = (p < p_0^{cap} ∧ p ∈ E)` and
   `in_prev = (p > 0 ∧ (p − 1) ∈ E)`:
   - `(0, 0)`: `q_p` (wire, `0` gates).
   - `(1, 0)`: `1` (constant) at `p = 0` (since `0 < p_0(q) ⇒ q_0 = 0`, flip gives `1`; `0 = p_0(q) ⇒ q_0 = 1`, no flip gives `1`);
     `q_p ∨ ¬seen_{p−1}` (truth table `0b1101`) for `p = 1, …, p_0^{cap} − 1` (`p_0^{cap} − 1` gates).
   - `(0, 1)`: `q_p ⊕ seen_{p−1}` for `p = 1, …, p_0^{cap}` (`p_0^{cap}` gates) and `¬q_p` for `p = p_0^{cap} + 1, …, m − 1`
     (`m − 1 − p_0^{cap}` NOT gates, each feeding primary read-address outputs): `m − 1` gates total.
   - `(1, 1)` (reachable iff `r ≥ 2`, since `{p − 1, p} ⊆ E` requires `|E| ≥ 2`): `¬(q_p ∧ seen_{p−1})` (NAND `0b0111`)
     for `p = 1, …, p_0^{cap} − 1` (`p_0^{cap} − 1` gates when `r ≥ 2`, `0` gates when `r = 1`).
3. **Exact count and distinctness:** All gate input pairs and truth tables are distinct, and every gate feeds at
   least one address wire (for `r ≥ 2`, `{p − 1, p}` has size `2 ≤ r`), giving exact count
   `G_A,j = (p_0^{cap} − 1) + (p_0^{cap} − 1) + (m − 1) + (p_0^{cap} − 1 if r ≥ 2 else 0) = (m − 1) + (2 if r = 1 else 3)·(m − r − 2)`.
   For every fixed `q`, `σ_q` is injective, so the `V(m − 1, r)` subsets `σ_q(E)` are pairwise distinct, yielding
   `R_j = B_j = V(m − 1, r)` and `U_j = C_a,j = w·V(m − 1, r)`. Exhaustive full-wire ODC scanning (`odc_scan.py --full`)
   verifies `0` removable gates on `(6, 3), (7, 3), (8, 3), (10, 5), (11, 5)`.

### 4.3 Query: `G_Q = Q(m, D)`

The circuit takes the rank `s` (`b = ⌈log₂ C(m, D)⌉` wires) and mask `z` (`m` wires), and outputs `v = 1_S` and `q_2 = z ⊕ v`. Because `q_1 = z`, `v`, `q_2`, and `c` are already primary inputs or primary outputs of `Query`, retaining `(q_1, v, q_2, c)` as client state adds zero gates to `G_Q`.

- **Unranking (uniform structural construction for all `(m, D)`).** Keep physical state flags `τ_1, …, τ_D`
  only for the non-zero remaining counts `t ∈ {1, …, D}` (initially `τ_D = 1`; the absorbing done state `t = 0`
  emits no gate and is tracked only at compile time) and a residual bus `s` on `b = ⌈log₂ C(m, D)⌉` wires.
  All internal wires are tracked as signed literals `(wire, polarity)` so every internal negation is absorbed into
  the 4-bit truth table of its consuming two-input gate (and outputs `v_p` are emitted non-negated, producing zero
  absorbable standalone NOT gates). At compile time the builder maintains, for each reachable *true* remaining
  count `t* ∈ {0, 1, …, D}`:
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
  - **Rule 5 (sound guard omission and `p ≤ 4` stay folding).**
    - *State-guard omission:* Set `ι_t = c_{w_t}` (omitting `τ_t`) iff for every other reachable true state
      `t' ∈ dom(I) \ {t}` (explicitly including `t' = 0` whenever `0 ∈ dom(I)`), either:
      (a) `max_{x ∈ I_{t'} mod 2^{w_t}} (x & ¬M_skip) < C(p, t)` (or `max(I_{t'} mod 2^{w_t}) < 2^{w_t − 1}` when
          `msb_only[t]` holds), or
      (b) `t = 1`, `t' ≥ 1`, and either `C(p, t') = 0` or (`C(p, t') ≤ C(p, 1)` and `w_{t'} ≥ w_1`).
      Otherwise set `ι_t = τ_t ∧ c_{w_t}`.
    - *Membership and state update:* Set `v_p = ∨_{t ∈ T} ι_t`. Update each `t ∈ {1, …, D}` reachable at `p − 1` by
      `τ'_t = stay_t ∨ ι_{t+1}` where normally `stay_t = τ_t ∧ ¬ι_t` (no `τ_0` wire is built). When `t = 1`,
      `0 ∉ dom(I)`, and `p ≤ 4` (which, since `D ≥ 3` is odd and `m ≥ 2D ⇒ m − D ≥ D`, holds iff
      `(m, D) ∈ {(6, 3), (7, 3)}` at `p = m − D`), set `stay_1 = ¬ι_1` and mark `r5b_fired = True` (omitting `∨ ι_2`
      when `ι_1` was guarded by `τ_1`, and omitting `∨ ι_2` at `p = 1` whenever `r5b_fired = True`).
  - **Rules 1, 2, and 4 (carry-delta residual update).** Truncate `s` to `b_{p−1} = ⌈log₂ max_{t ∈ T'} C(p, t)⌉`.
    - *Rule 1 (skip `t = 1`):* State `t = 1` transitions to `t* = 0`, which never reads `s` again; emit zero
      residual-update gates for `t = 1`.
    - *Rule 2 (no high-bit clearing):* For each `t ≥ 2` with a comparison above, update only bits
      `j < min(b_{p−1}, w_t, r_t)`.
    - *Rule 4 (multi-step carry-delta / MSB observability folding):* Normally bit `j < r_t` updates as
      `s_j ← s_j ⊕ (ι_t ∧ (c_j ⊕ k_j))` (one gate for `ι_t ∧ ¬c_j` when `k_j = 1`). Rule 4b is eligible at
      `(p, t, j)` only when every pending shift `j_1 ∈ P_t` satisfies either `(j_1 ≥ r_t ∧ j < j_1)` (the old shift
      `j_1` is strictly above bit `j` and dropped by the `r_t`-bit window at the end of step `p`) or
      `(j_1 = j ∧ k_j = 1)` (same bit `j` with `flip_j = 0`, which preserves the single `+2^j` shift without
      stacking). When eligible, `c_j ≠ 0`, and `low = C(p, t) mod 2^j > 0`, let
      `s_min = (C(p, t) & ¬(2^j − 1)) + 2^j`. (Note `j < r_t ⇒ 2^j < C(p, t − 1)`, so `s_min < C(p + 1, t)` always;
      and for any `j ≤ r_t − 2`, `s_min + 2^j < C(p, t) + 2^{j+1} ≤ C(p, t) + 2^{r_t − 1} < C(p, t) + C(p, t − 1) =
      C(p + 1, t)`, so ONLY `j = r_t − 1` can ever satisfy `s_min + 2^j ≥ C(p + 1, t)` — which together with the
      eligibility guard structurally enforces `|P_t| ≤ 1` for all `(m, D)`.) When `s_min + 2^j ≥ C(p + 1, t)`,
      `c_j = 0` occurs on `[C(p, t), C(p + 1, t))` only on the single block `[s_min, min(C(p + 1, t) − 1, s_min + low − 1)]`,
      whose true residual `y = s − C(p, t)` lies in `[y_min, y_max]` with `y_min = s_min − C(p, t)` and
      `y_max = min(C(p + 1, t) − 1, s_min + low − 1) − C(p, t)`. Require `y_max < 2^j` and test the forced-take chain
      `(p − k, t − k)` for `k = 1, 2, …` (updating `y_min ← y_min − C(p − k, t − k)`, `y_max ← y_max − C(p − k, t − k)`
      after each step): if at every step `y_min ≥ C(p − k, t − k)` and `y_max < 2^j` until `t − k = 1` or
      `⌈log₂ C(p − k, t − k − 1)⌉ ≤ j` (bit `j` dropped), replace `ι_t ∧ (c_j ⊕ k_j)` with `ι_t` when `k_j = 0`
      (`s_j ← s_j ⊕ ι_t`, 1 gate) and with `0` when `k_j = 1` (0 gates).
- **Whole-range simulation invariant and proof of correctness for all odd `D` (`3 ≤ D ≤ m/2`).**
  For any valid input rank `s_0 ∈ [0, C(m, D))`, let `S ⊆ [m]` be the `s_0`-th `D`-subset in colex order, and at the
  start of step `p` let `(t*, r*)` be the *exact mathematical greedy state*: `t* = |S ∩ {0, …, p}| ∈ {0, …, D}` and
  `r* = Σ_{u=1..t*} C(c_u, u) ∈ [0, C(p + 1, t*))`. Let `s_bus = int(s[:b_p])` be the integer on the physical bus.
  We prove by downward induction on `p = m − 1, …, 0` that every valid input satisfies:
  - **(I1 — State flags):** For every `t ∈ T` with `t ≥ 2`, `τ_t = [t* = t]`. For `1 ∈ T`: if `r5b_fired = False`
    (which holds at every step for all `(m, D) ∉ {(6, 3), (7, 3)}`, and for `p ≥ m − D` on `(6, 3)` and `(7, 3)`),
    `τ_1 = [t* = 1]`; if `r5b_fired = True` (which occurs only for `(m, D) ∈ {(6, 3), (7, 3)}` at steps `p < m − D`,
    i.e., `p ≤ 3`), `τ_1 = 1` when `t* = 1`, `τ_1 = 0` when `t* = 0`, and when `t* ≥ 2`, `τ_1 ∈ {0, 1}` with
    `τ_1 = 1` guaranteed whenever `r* < p`.
  - **(I2 — Residual and pending shift):** If `t* ≥ 1`, then `s_bus mod 2^{w_{t*}} = r* + δ`, where either `δ = 0`,
    or `δ = 2^j` with `j ∈ P_{t*}`, `j < w_{t*}`, and `(p, t*, r*, j)` satisfies the forced-take chain contract
    (`C(p − k, t* − k) ≤ r*_k < 2^j` until `t* − k = 1` or `r_{t* − k} ≤ j`). Moreover, if
    `msb_only[t*] = (w_{t*} − 1, C(p, t*))`, then `s_{w_{t*} − 1} = [r* ≥ C(p, t*)]`.
  - **(I3 — Sound true-state bus inclusion):** `t* ∈ dom(I)` and `s_bus ∈ I_{t*}` (indexed by the *true* state `t*`,
    never by a spurious flag).

  *Proof of induction.*
  - *Base (`p = m − 1`):* `t* = D`, `r* = s_0 ∈ [0, C(m, D))`, `τ_D = 1`, `s_bus = s_0 ∈ I_D = {[0, C(m, D) − 1]}`,
    `δ = 0`, `P_D = ∅`, `r5b_fired = False`. Thus (I1)–(I3) hold.
  - *Step `p` comparisons:* If `t* ≥ 1`, `c_{w_{t*}} = [r* ≥ C(p, t*)]`: when `msb_only[t*]` holds this is (I2);
    when `δ = 0`, `r* < C(p + 1, t*)` so every Rule-3 skipped bit `j ≥ r_{t*}` has `r*_j = 0` on the boundary prefix
    above `j`, leaving `c_{w_{t*}}` exact; when `δ = 2^j` (`P_{t*} ≠ ∅`), Rule 3 is disabled (`M_skip = 0`) and (I2)
    guarantees `C(p, t*) ≤ r* < 2^j`, so `s_lo = r* + 2^j ≥ r* ≥ C(p, t*)` (giving `c_{w_{t*}} = 1`) and agrees with
    `r*` on all bits `< j` (giving identical carries `c_0, …, c_{j−1}` and identical low-`j` difference bits).
  - *Step `p` guard omission:* For every active `t ≠ t*`, (I3) ensures `s_bus ∈ I_{t*}`. Under clause (a),
    `s_bus mod 2^{w_t} ∈ I_{t*} mod 2^{w_t}` has masked value `< C(p, t)` (or `< 2^{w_t − 1}` under `msb_only[t]`),
    forcing `c_{w_t} = 0` and hence `ι_t = 0 = τ_t ∧ c_{w_t}`. Under clause (b) (`t = 1`, `t* ≥ 1`), whenever
    `c_{w_1} = 1` we have `s_bus mod 2^{w_{t*}} ≥ s_bus mod 2^{w_1} ≥ C(p, 1) ≥ C(p, t*)`, so `ι_{t*} = 1` already
    sets `v_p = 1`; `t = 1` does not modify `s` (Rule 1), no `τ_0` wire exists, and `stay_1 = τ_1 ∧ ¬ι_1` is still
    `0` when `τ_1 = 0` (while if `r5b_fired`, `p ≤ 3` and `C(q, t') ≤ C(q, 1) = q` for every `q ≤ 3, t' ≥ 2`, so any
    `τ_1 = 1` during `t* ≥ 2` can fire `ι_1 = 1` only when `ι_{t*} = 1` already fires). Thus `v_p = [t* ≥ 1 ∧ r* ≥ C(p, t*)] = [p ∈ S]`,
    and for every `t ≥ 2`, `ι_t = [t* = t ∧ r* ≥ C(p, t)]` is exact!
  - *Preservation to `p − 1`:*
    - *(I1):* Exactness of `ι_t` for `t ≥ 2` immediately yields `τ'_t = [t*' = t]` for all `t ≥ 2`. For `t = 1`,
      when `r5b_fired = False` and Rule 5b does not fire, `ι_1` is `1` on `t* = 1` iff `r* ≥ C(p, 1)` and `τ_1 = 0`
      on `t* ≠ 1`, so `τ'_1 = [t*' = 1]`.
      - When Rule 5b fires (`0 ∉ dom(I)`, `p ≤ 4`, i.e., `(m, D) ∈ {(6, 3), (7, 3)}` at `p = m − D`), `stay_1 = ¬ι_1`
        yields `τ'_1 = 1` on `t*' = 1` (`t* = 1, ι_1 = 0` or `t* = 2, ι_2 = 1`), `τ'_1 = 0` on `t*' = 0` (`t* = 1,
        ι_1 = 1, ι_2 = 0`), and on `t*' ≥ 2`: if `ι_1` is guarded (`(7, 3)` at `p = 4`), `t* ≥ 2 ⇒ τ_1 = 0 ⇒ ι_1 = 0
        ⇒ stay_1 = ¬ι_1 = 1` (which also makes `∨ ι_2` redundant since `ι_2 = 1 ⇒ t* = 2 ⇒ stay_1 = 1`); if `ι_1` is
        unguarded (`(6, 3)` at `p = 3`), any `t*' ≥ 2` with `r*' < p − 1 = 2` had either `t* = t*' ≥ 2, r* = r*' < 2 < 3 = C(3, 1)`
        or `t* = 3, r* = r*' + C(3, 3) = r*' + 1 < 3 = C(3, 1)`, so in both cases `s_bus mod 2^{w_1} = r* < 3` (since
        `δ = 0` at `p = 3` on `(6, 3)`), giving `ι_1 = 0` and hence `τ'_1 = stay_1 = 1`.
      - At subsequent steps `p ≤ 3` with `r5b_fired = True` (i.e., `p ∈ {2, 1}` on `(6, 3)` and `p ∈ {3, 2, 1}` on
        `(7, 3)`), whenever `t*' ≥ 2` and `r*' < p − 1`: either `t* = t*' ≥ 2` stayed with `r* = r*' < p − 1 < p`
        (so by the induction hypothesis `τ_1 = 1`, and `s_bus mod 2^{w_1} = r* < p = C(p, 1)` gives `ι_1 = 0`), or
        `t* = t*' + 1 ≥ 3` took `p` (`C(p, t*) = 1` on `p = 3, t* = 3`, the only reachable case) with
        `r* = r*' + 1 < (p − 1) + 1 = p` (so again by the induction hypothesis `τ_1 = 1` and `ι_1 = 0`), yielding
        `τ'_1 = stay_1 = τ_1 ∧ ¬ι_1 = 1`. In particular, at `p = 1`, `t* = 2` implies `r* ∈ [0, C(2, 2)) = {0}`, so
        `r* = 0 < 1 = p` gives `τ_1 = 1` by (I1), and by (I2) the bus LSB satisfies `s_bus[0] = (r* + δ) mod 2 = 0`
        (since `C(1, 2) = 0` and `w_2 = 0`, no shift is active at `p = 1`), giving `ι_1 = τ_1 ∧ s_bus[0] = 0` and
        hence `stay_1 = τ_1 ∧ ¬ι_1 = 1`, making `∨ ι_2` redundant (`stay_1 ∨ ι_2 = stay_1`). (Both `(6, 3)` and `(7, 3)`
        are also verified exhaustively over all ranks and masks, and mechanically for the strengthened (I1), inside
        `costs.small_case_test()`.)
    - *(I2):* Only `ι_{t*}` (when `t* ≥ 2`) can fire among `t ≥ 2`, so `s` is unchanged on `t* ≤ 1` or on non-takes
      (`r* < C(p, t*)`, which by (I2) forces `δ = 0`). When `t* ≥ 2` takes `p`, bits `j < r_{t*}` receive
      `((r* + δ) − C(p, t*)) mod 2^{r_{t*}}` plus `+2^j` if Rule 4b folds bit `j` on `c_j = 0`; any shift bit `≥ r_{t*}`
      is dropped by the `r_{t*}`-bit window, any shift bit `< r_{t*}` is recorded in `P'_{t* − 1}` and continues the
      verified forced-take chain, and if `t*' = t* − 1` is entered exclusively via `j = r_{t*} − 1` with `P_{t*} = ∅`
      and `s_min − C(p, t*) = C(p − 1, t*')`, every `r*' ≥ C(p − 1, t*')` has `s'_{r_{t*} − 1} = 1` and every
      `r*' < C(p − 1, t*')` has `s'_{r_{t*} − 1} = 0`, establishing `msb_only[t*']`.
    - *(I3):* Each true transition into `t*'` is soundly mapped into `I'_{t*'}`: `t* = 0` stays or receives
      `t* = 1` taking `p` (`s_bus mod 2^{w_1} = p`); `t* = t` staying has `δ = 0` and `s_bus mod 2^{w_t} < C(p, t)`;
      `t* = t + 1` taking `p` has `s_bus mod 2^{w_{t+1}} ∈ [C(p, t + 1), C(p + 1, t + 1) − 1]` (or up to
      `2^{w_{t+1}} − 1` when `P_{t+1} ≠ ∅`), subtracts `C(p, t + 1)` mod `2^{r_{t+1}}` while preserving bits `≥ r_{t+1}`,
      and includes `+2^{sj}` for every `sj ∈ P'_{t*'}`. Because `split_blocks_c` (enclosing block hull whenever
      first and last block indices `k, ke` satisfy `ke − k > 4`, i.e., at least six blocks) and `merge_iv_c`
      (enclosing hull whenever `len(res) > 8`, i.e., at least nine disjoint merged intervals) are monotone
      over-approximations and step `p − 1` reduces mod `2^{b_{p−1}}`, `s'_bus ∈ I'_{t*'}` holds universally. ∎
- **Query.** `q_2 = z ⊕ v`, one XOR (or XNOR if a primary output `v_p` is emitted as a negated wire) per coordinate.

The gate builder (`Circuit.gate`) folds constant inputs, single-argument truth tables, equal inputs `f(x, x)`, and
complementary inputs `f(x, ¬x)` / `f(¬x, x)` to the resulting constant, wire, or NOT (cancelling double negations
`¬(¬x) = x`), canonicalizes argument order, and merges identical gates. `Q(m, D)` is the number of gates that feed an
output, and `costs.py` computes it by building this circuit (`build_query`) via one uniform code path at every `(m, D)`.
The construction is deterministic, so `Q` is a fixed integer for each `(m, D)`; it is a procedure-defined count
(rules §3, §8).

**Restricted-ODC verification scope (exhaustive vs. sampled):**
- *Exhaustively verified `0` removable gates (`{0, 1, a, ¬a, b, ¬b}` and absorbable `NOT`s):* all **83** odd-`D`
  parameter pairs with `3 ≤ D ≤ m/2` and `C(m, D) ≤ 50,000` (`D = 3, m = 6..67`; `D = 5, m = 10..24`;
  `D = 7, m = 14..18`; `D = 9, m = 18` — covering all 10 exhaustive small cases and both `10^9` instances `(16, 5)`
  and `(23, 5)`).
- *Exact full-circuit witness certification (`0` removable gates across 100% of gates via explicit valid ranks in
  `[0, C(m, D))`):* the 6 larger listed instances `(20, 7)` (`7.75 × 10^4` ranks), `(29, 5)` (`1.19 × 10^5`),
  `(23, 9)` (`8.17 × 10^5`), `(29, 7)` (`1.56 × 10^6`), `(27, 11)` (`1.30 × 10^7`), and `(32, 13)` (`3.47 × 10^8`).
- *Covered by uniform structural construction (plus dense witness-targeted sampling on launch headlines):* every
  remaining `(m, D)` with `C(m, D) > 50,000` not in the 6 witness-certified instances above (including `(33, 9)` at
  `3.86 × 10^7` ranks, `(36, 9)` at `9.41 × 10^7` ranks, and all instances with `C(m, D) > 3.5 × 10^8`). On the
  `10^{16}` and `10^{24}` launch instances — `(40, 17)` (`1,500` sampled gates), `(46, 13)` (`1,500` sampled gates),
  `(65, 29)` (`800` sampled gates), and `(74, 25)` (`800` sampled gates) — dense state-stratified and
  `(p, t, j)`-targeted sampling found `0` candidate removable gates and `0` absorbable NOTs. No all-`(m, D)` analytic
  proof is claimed that rules out an isolated multi-step arithmetic coincidence at arbitrary unverified sizes.

**Exact `Q(m, D)` values for the 33 listed points:**

| `(m, D)` | `Q(m, D)` | `(m, D)` | `Q(m, D)` | `(m, D)` | `Q(m, D)` | `(m, D)` | `Q(m, D)` |
|---|---:|---|---:|---|---:|---|---:|
| (16, 5) | 766 | (20, 7) | 1,597 | (23, 5) | 1,486 | (23, 9) | 2,670 |
| (27, 11) | 4,380 | (29, 5) | 2,220 | (29, 7) | 3,449 | (32, 13) | 7,561 |
| (33, 9) | 6,051 | (35, 15) | 10,004 | (36, 9) | 7,200 | (36, 15) | 10,865 |
| (40, 17) | 15,184 | (41, 11) | 11,520 | (41, 17) | 16,197 | (43, 13) | 15,057 |
| (45, 19) | 21,703 | (46, 13) | 17,295 | (51, 15) | 24,725 | (52, 23) | 33,922 |
| (53, 17) | 30,430 | (53, 23) | 35,806 | (56, 17) | 34,445 | (56, 25) | 42,492 |
| (60, 19) | 44,373 | (61, 27) | 55,311 | (64, 21) | 55,917 | (65, 29) | 67,348 |
| (66, 21) | 59,931 | (70, 23) | 73,455 | (74, 25) | 89,085 | (30, 11) | 5,862 |
| (33, 13) | 8,189 |  |  |  |  |

**Exhaustive small-case, invariant, and branch-coverage test (rules §8.5).** `costs.small_case_test()`
exhaustively verifies all **10** cases in `SMALL_CASES` on **every** valid rank `s ∈ [0, C(m, D))` and **every**
mask `z ∈ {0, 1}^m` (2,058,670,336 exhaustive output-wire checks in ~4.5 s via chunked bit-slicing), and
mechanically verifies the simulation invariant (I1)–(I3) (`check_unrank_invariant`) at every step `p = m − 1, …, 0`
and every valid rank `s ∈ [0, C(m, D))` (covering `(6, 3, 3)` within the exhaustive `(6, 3)` sweep, where at `p = 2`
`T = {2: 1, 1: 0, 3: 0}`, no `τ_0` wire exists, and `s_bus = 2 ∈ I_2 = {[0, 3]}`).

**Construction-branch coverage relationship (`SMALL_CASES` vs. listed `PARAMS`):**
- *Rule-level tags:* The 21 firing `_hit(tag)` tags in `build_unrank` and its interval helpers mark every
  **rule-level** construction decision: `block_hull_collapse`, `carry_kb0`, `carry_kb1`, `const_zero`,
  `iv_hull_collapse`, `rule1_skip_t1`, `rule2_trim_rem_w`, `rule3_cap_prefix_skip`, `rule3_only_msb_ge`,
  `rule4_normal_kb0`, `rule4_normal_kb1`, `rule4b_1step_kb0`, `rule4b_1step_kb1`, `rule4b_multistep_kb1`,
  `rule4b_pend_skip`, `rule5_guarded`, `rule5_t1_dom`, `rule5_unguarded`, `rule5b_final_p1`, `rule5b_skip_or_above`,
  and `rule5b_stay1`. (The formatted tag at `costs.py` Rule 4b can also synthesize a 22nd string,
  `rule4b_multistep_kb0`, which never fires in `SMALL_CASES` or any listed `PARAMS`.)
- *Line- and instruction-level backing (covering low-level gate simplification too):* Low-level gate simplification
  and helper internals that are not individually tagged — including `lgate` constant/equal-input folds,
  single-argument tables, and polarity choices, `Circuit.gate` canonicalization/deduplication, output negation,
  `_check_multistep_r4b` returns, and `r4b_msb_only` setup — are backed independently by both source-line coverage
  and Python bytecode instruction-level coverage (`sys.settrace` with `f_trace_opcodes = True`, recording
  `(co_qualname, f_lasti, f_lineno)` across every `costs.py` function run during `build_unrank` and `build_query`,
  including `lgate` and `Circuit.gate`):
  - *Source lines (`trace.Trace` over `build_unrank` + helpers):* **289** lines executed by the 10 exhaustive
    `SMALL_CASES` alone vs. **274** lines executed by all 33 listed `PARAMS` (**0** missing lines).
  - *Bytecode instructions (`sys.settrace` `f_lasti` across all `costs.py` functions):* during `build_unrank`,
    **2,781** distinct instructions executed by `SMALL_CASES` vs. **2,647** executed by all 33 listed `PARAMS`
    (**0** missing instructions); during full `build_query`, **2,945** distinct instructions executed by
    `SMALL_CASES` vs. **2,811** executed by all 33 listed `PARAMS` (**0** missing instructions).
- *Executable subset assertion:* `costs.branch_coverage_report(SMALL_CASES, PARAMS)` — invoked and asserted inside
  `costs.small_case_test()` — verifies mechanically that the set of rule-level tags fired by all 31 listed
  `PARAMS` is a subset of the set fired by the 10 exhaustive `SMALL_CASES` alone (`missing == []`).

| Exhaustive `(m, D)` | `C(m, D)` | Masks `2^m` | Output checks | New construction branches covered |
|---|---:|---:|---:|---|
| `(6, 3)` | 20 | 64 | 15,360 | `const_zero`, `carry_kb0/1`, `rule3_only_msb_ge`, Rules 1 & 2, `rule4_normal_kb0/1`, `rule4b_1step_kb0/1`, `rule5_guarded/unguarded/t1_dom`, `rule5b_stay1` & `rule5b_final_p1` |
| `(7, 3)` | 35 | 128 | 62,720 | `rule5b_skip_or_above` (`ι_1` guarded at `p=4`) |
| `(8, 3)` | 56 | 256 | 229,376 | `rule3_cap_prefix_skip` (`M_skip`) |
| `(9, 3), (10, 3), (10, 5), (11, 3), (11, 5)` | 84..462 | 512..2,048 | 36,642,816 | All remaining odd `D` with `6 ≤ m ≤ 11` |
| `(14, 7)` | 3,432 | 16,384 | 1,574,436,864 | `rule4b_multistep_kb1` (`p=7, t=7` & `p=6, t=6`, `j=2`) and `rule4b_pend_skip` |
| `(15, 3)` | 455 | 32,768 | 447,283,200 | `merge_iv_c` interval hull collapse (`len(res) > 8`, at least nine disjoint intervals) and `split_blocks_c` block hull collapse (first and last block indices `k, ke` with `ke − k > 4`, at least six blocks) |

**Per-branch coverage report (`costs.branch_coverage_report()`, asserted inside `small_case_test()`):**

| Construction branch | Exhaustive firings (`SMALL_CASES`) | Listed `PARAMS` firings (33 pts) | Exhaustive `(m, D)` cases firing it |
|---|---:|---:|---|
| `block_hull_collapse` | 8 | 12,855 | `(15,3)`×8 |
| `carry_kb0` | 523 | 169,989 | `(6,3)`×8, `(7,3)`×16, `(8,3)`×22, … (all 10) |
| `carry_kb1` | 536 | 158,306 | `(6,3)`×15, `(7,3)`×22, `(8,3)`×29, … (all 10) |
| `const_zero` | 38 | 509 | `(6,3)`×3, `(7,3)`×3, `(8,3)`×3, … (all 10) |
| `iv_hull_collapse` | 1 | 195 | `(15,3)`×1 |
| `rule1_skip_t1` | 63 | 930 | `(6,3)`×3, `(7,3)`×4, `(8,3)`×5, … (all 10) |
| `rule2_trim_rem_w` | 176 | 14,956 | `(6,3)`×6, `(7,3)`×8, `(8,3)`×10, … (all 10) |
| `rule3_cap_prefix_skip` | 18 | 2,701 | `(8,3)`×1, `(9,3)`×1, `(10,3)`×1, … (8 cases) |
| `rule3_only_msb_ge` | 1 | 0 | `(6,3)`×1 |
| `rule4_normal_kb0` | 346 | 156,471 | `(6,3)`×5, `(7,3)`×8, `(8,3)`×11, … (all 10) |
| `rule4_normal_kb1` | 335 | 145,451 | `(6,3)`×7, `(7,3)`×11, `(8,3)`×16, … (all 10) |
| `rule4b_1step_kb0` | 13 | 999 | `(6,3)`×1, `(7,3)`×1, `(8,3)`×1, … (all 10) |
| `rule4b_1step_kb1` | 15 | 1,103 | `(6,3)`×1, `(7,3)`×1, `(8,3)`×1, … (all 10) |
| `rule4b_multistep_kb1` | 2 | 535 | `(14,7)`×2 |
| `rule4b_pend_skip` | 4 | 3,395 | `(14,7)`×4 |
| `rule5_guarded` | 222 | 15,852 | `(6,3)`×7, `(7,3)`×10, `(8,3)`×13, … (all 10) |
| `rule5_t1_dom` | 12 | 0 | `(6,3)`×2, `(7,3)`×2, `(8,3)`×2, … (6 cases) |
| `rule5_unguarded` | 17 | 34 | `(6,3)`×2, `(7,3)`×2, `(8,3)`×2, … (all 10) |
| `rule5b_final_p1` | 2 | 0 | `(6,3)`×1, `(7,3)`×1 |
| `rule5b_skip_or_above` | 1 | 0 | `(7,3)`×1 |
| `rule5b_stay1` | 2 | 0 | `(6,3)`×1, `(7,3)`×1 |

In addition, `small_case_test()` runs supplementary functional checks on `REGIME_CASES` (9 larger instances
including all six `10^9`/`10^{16}`/`10^{24}` launch points; 205 to 239 deduplicated deterministic `(s, z)` inputs
per case, +143,832 output-wire checks, plus `verify_drop_p0_small()` adding 66,178,504 DROP-p0 answer/reconstruction checks → 2,124,992,672 total in ~10 s); **no** §8.5 branch coverage is claimed
from `REGIME_CASES`.

### 4.4 Reconstruction: `G_R = G_beta(m, D) + w·(4·V(m − 1, r) − 1) + 3·(w − 1)`

The reconstruction circuit takes `(q_1, v, q_2, c)` and the `2·V(m − 1, r)` answer blocks `a_{1, E}, a_{2, E}`
(`w` bits each), and consists of three parts:

1. **Joint two-server scalar coefficients `β_1(E), β_2(E)` (`G_beta(m, D)` gates):**
   Put `p_0^{cap} = m − r − 1 ≥ 4`, `v_{p_0}^{last} = m − r − 3 ≥ 2`, and note that the protocol enforces
   `q_2 = q_1 ⊕ v` on every valid execution. On the `r` tail coordinates `k ∈ T := {p_0^{cap}, …, m − 2}`, we have
   `v'_{1, k} = v'_{2, k} = v_{k + 1}`, `q'_{1, k} = q_{1, k + 1}`, and `q'_{2, k} = q_{2, k + 1} = q_{1, k + 1} ⊕ v_{k + 1}`
   unconditionally. This yields four exact cross-server identities that we exploit directly so zero wire
   equivalences remain across the joint circuit:
   - *(T1 — Tail `u_1` sharing):* For every `k ∈ T`, `(¬v'_{2, k}) ∧ q'_{2, k} = (¬v_{k+1}) ∧ (q_{1, k+1} ⊕ v_{k+1}) = (¬v_{k+1}) ∧ q_{1, k+1}` identically on both servers.
   - *(T2 — Tail `allS` CSE):* For every `E ⊆ T` (`2 ≤ |E| ≤ r`), `allS_1(E) = allS_2(E) = ⋀_{k ∈ E} v_{k+1}` merges by CSE (`2^r − 1 − r` shared gates).
   - *(T3 — `q1_par` prefix reuse):* Writing `E_{tail} = {m − r, …, m − 2} ⊆ T` (size `r − 1`) and
     `q1_{pref} = ⊕_{p=0}^{m−r} q_{1, p}`, we have `parQ_1(E_{tail}) = ⊕_{p=m−r+1}^{m−1} q_{1, p}`, so
     `q1_{par} = q1_{pref} ⊕ parQ_1(E_{tail})` (1 XOR reusing `parQ_1(E_{tail})`) and `q1_{par} ⊕ parQ_1(E_{tail}) = q1_{pref}`
     identically.
   - *(T4 — Tail `parQ_2` / `p_{adj, 2}` elimination under `allS[E] = 1`):* For any pure tail subset `E ⊆ T`,
     `m_{bit}` is multiplied by `allS[E]`, which forces `v_{k+1} = 1` and hence `q_{2, k+1} = ¬q_{1, k+1}` for
     every `k ∈ E`. Therefore, whenever `allS[E] = 1`, `parQ_2(E) = (|E| mod 2) ⊕ parQ_1(E)`. In particular:
     - For `E = E_{full} = T` (`|E| = r`), server 2 reuses `parQ_1(E_{full})` directly (`m_{bit} = (¬ṽ_{p_0}) ∨ parQ_1(E_{full})`
       if `r` is odd, `¬(ṽ_{p_0} ∧ parQ_1(E_{full}))` if `r` is even).
     - For every `E ⊆ T` of size `r − 1`, since `|q_2| = 1 ⊕ |q_1|`, we have
       `p_{adj, 2}(E) = (1 ⊕ |q_1|) ⊕ (r − 1) ⊕ ((r − 1) ⊕ parQ_1(E)) = 1 ⊕ |q_1| ⊕ parQ_1(E) = p_{adj, 1}(E) ⊕ (r mod 2)`.
       Thus for `E = E_{tail}`, both servers use `q1_{pref}` directly (no `p_{adj}` gate); for the remaining `r − 1`
       tail `(r − 1)`-subsets, server 2 reuses `p_{adj, 1}(E)` directly (absorbing any `r mod 2` flip into `m_{bit}`).
     - Because no pure tail subset `E ⊆ T` of size `r − 1` or `r` needs `parQ_2(E)`, server 2 omits building
       `parQ_2(E)` for every `E ⊆ T` (`2 ≤ |E| ≤ r`), saving `parq_{skip}(m, D) = Σ_{s=2..r} C(h_s − p_0^{cap}, s)` gates.

   Accounting gate by gate:
   - *Shared across both servers:*
     - `dv_k = v_k ⊕ v_{k+1}` for `k = 0, …, p_0^{cap} − 1` (`p_0^{cap}` gates);
     - for `r = 1`: `q1_par = ⊕_{p=0}^{m−1} q_{1, p}` (`m − 1` gates);
     - for `r ≥ 2`: `q1_{pref} = ⊕_{p=0}^{m−r} q_{1, p}` (`m − r` gates), `q1_par = q1_{pref} ⊕ parQ_1(E_{tail})` (`1` gate),
       `g_par = v_0 ⊕ ⊕_{p=1}^{m−1} (q_{1, p} ∨ v_p)` (`2m − 2` gates), and `tail_nvq_qq[k] = (¬v_{k+1}) ∧ q_{1, k+1}`
       for `k ∈ T` (`r` gates): total `shared(m, D) = p_0^{cap} + (m − r + 1) + (2m − 2) + r`.
   - *Per-server base for each `j ∈ {1, 2}`* (`4·p_0^{cap} + 3·v_{p_0}^{last}` gates each):
     - `seen_0 = q_0`, `seen_p = seen_{p−1} ∨ q_p` for `p = 1, …, p_0^{cap} − 1` (`p_0^{cap} − 1` gates);
     - `ṽ_{p_0}`: `q_0 ∧ v_0` (`1` gate), for `p = 1, …, v_{p_0}^{last} − 1`: `first_p = q_p ∧ ¬seen_{p−1}` (`0b0100`),
       `first_p ∧ v_p`, OR into accumulator (`3·(v_{p_0}^{last} − 1)` gates), plus final
       `(¬seen_{v_{p_0}^{last} − 1} ∧ v_{v_{p_0}^{last}})` (`0b0010`) ORed in (`2` gates): `3·v_{p_0}^{last}` gates total;
     - `q'_k = seen_k ∧ q_{k+1}` for `k < p_0^{cap}` (`p_0^{cap}` gates) and `q'_k = q_{k+1}` (wire) for `k ≥ p_0^{cap}`;
     - `v'_k = v_k ⊕ (seen_k ∧ dv_k)` for `k < p_0^{cap}` (`2·p_0^{cap}` gates) and `v'_k = v_{k+1}` (wire) for `k ≥ p_0^{cap}`;
     - `g_{bit}` (`1` gate): for `r = 1`, `(¬ṽ_{p_0}) ∨ q1_par` (`0b1011`) on server 1 and `¬(ṽ_{p_0} ∧ q1_par)`
       (`0b0111`) on server 2; for `r ≥ 2`, `(¬ṽ_{p_0}) ∨ g_par` (`0b1011`).
     - Sum: `(p_0^{cap} − 1) + 3·v_{p_0}^{last} + 3·p_0^{cap} + 1 = 4·p_0^{cap} + 3·v_{p_0}^{last}` gates.
   - *Per-server subset body:*
     - For `r = 1`: `β_j(∅) = g_{bit}` (`0` extra), and `β_j({k}) = v'_k ⊕ (ṽ_{p_0} ∧ q'_k)` for `k = 0, …, m − 2`
       (`2·(m − 1)` gates).
     - For `r ≥ 2`:
       - `allS[E]` (`2 ≤ |E| ≤ r`): `V(m − 1, r) − m` per server, minus `2^r − 1 − r` shared tail CSE gates (T2).
       - `u_1[{k}]`: `2` gates for `k < p_0^{cap}` and `1` gate for `k ∈ T` (reusing `tail_nvq_qq[k]` by T1):
         `p_0^{cap} + (m − 1)` per server; `u_1[E]` for `2 ≤ |E| ≤ r`: `3·(V(m − 1, r) − m)` per server.
       - `parQ[E]` (`2 ≤ s ≤ r`, `E ⊆ [h_s]`): `parq_0(m, D) = Σ_{s=2..r} C(h_s, s)` on server 1, and
         `parq_0(m, D) − parq_{skip}(m, D)` on server 2 (omitting `E ⊆ T` by T4).
       - Output `β_j(E)`: `β_j(∅) = g_{bit}` (`0` extra); `2·(V(m − 1, r − 2) − 1)` for `1 ≤ |E| ≤ r − 2`;
         `4·C(m − 1, r − 1)` for `|E| = r − 1` minus `1` `p_{adj}` gate on server 1 (`E_{tail}`, T3) and `r`
         `p_{adj}` gates on server 2 (all `r` tail `(r − 1)`-subsets, T4); `3·C(m − 1, r)` for `|E| = r`.
     - All remaining gate inputs are disjoint across gate families and servers, so `G_beta(m, D)` is exact.
   - *Full-wire real-database ODC verification:* Exhaustive **full-wire** real-database single-gate ODC scanning
     (testing every gate against constants `{0, 1}`, own inputs `{a, ¬a, b, ¬b}`, AND every non-descendant existing
     wire `w, ¬w` in the entire joint two-server circuit, under the protocol constraint `q_2 = q_1 ⊕ v` over ALL
     valid `(S, z)` AND ALL `C(m, D)` basis databases) confirms **0 removable gates** on `(6, 3)` (`1,280 × 20`),
     `(7, 3)` (`4,480 × 35`), and `(10, 5)` (`258,048 × 252`).

2. **Block accumulation (`w·(4·V(m − 1, r) − 1)` gates):**
   For each copy `cp ∈ [w]` and each `E ⊆ [m − 1]` (`|E| ≤ r`, `B = V(m − 1, r)` sets), compute
   `t_{E, cp} = (a_{1, E}[cp] ∧ β_1(E)) ⊕ (a_{2, E}[cp] ∧ β_2(E))` (`3` gates per `E` per copy) and XOR the `B`
   terms (`B − 1` gates per copy): `w·(3B + B − 1) = w·(4·V(m − 1, r) − 1)` gates. Every `β_j(E)` is non-constant
   and takes `1` on high-weight queries `|q_j ⊕ 1_{σ_{q_j}(E)}| ≥ D` where `a_{j, E}[cp]` varies freely across
   databases, so no accumulation gate is padding.

3. **Copy selection (`3·(w − 1)` gates):**
   A balanced binary tree of `w − 1` two-way multiplexers `a ⊕ (sel ∧ (a ⊕ b))` (3 gates each) on the 15 wires of
   `c`: `3·(w − 1)` gates.

`costs.py` verifies the exact closed forms `GA_drop_p0`, `G_beta_drop_p0`, and `G_R` against explicitly built
circuits (including `r = 1, 2, 3, 4, 5` up to `(22, 11)` and multi-copy `w_rec = 2, 4`) and checks exhaustive
end-to-end PIR correctness over all `(S, z)` and all basis databases on `(6, 3), (7, 3), (8, 3), (10, 5)` inside
`small_case_test()`.

## 5. The cost theorem

Collecting §4, each server has `S_j = w·2^m`, `R_j = B_j = V(m − 1, r)`, `U_j = w·V(m − 1, r)`,
`G_A,j = (m − 1) + (2 if r = 1 else 3)·(m − r − 2)`, `G_P,j = w·Z(m, D)`, `C_q,j = m`, and `C_a,j = w·V(m − 1, r)`.
The client has `G_Q = Q(m, D)` and `G_R = G_beta(m, D) + w·(4·V(m − 1, r) − 1) + 3·(w − 1)`. Both servers are
identical, so the scored costs are

    W = w·V(m − 1, r) + G_A,   S = w·2^m,   C = m + w·V(m − 1, r),   L = G_Q + G_R,   P = w·2^m + w·Z(m, D),

with perfect correctness and perfect privacy. These are exact counts, not bounds, for the circuits described.
At `n = 10^14` (`m = 41, D = 11`, `r = 5`, `n0 = 103,529,249,767,424`, padded by 1):

- `R = B = V(40, 5) = 760,099` (down from `V(41, 5) = 862,190`, **−11.84%**)
- `G_A = 40 + 3·34 = 142`
- `G_Q = 11,520`, `G_beta(41, 11) = 12,321,652`, `G_R = 99,640,083,313`
- **`W = 24,906,924,174`**, `S = 72,057,594,037,927,936`, **`C = 24,906,924,073`**, **`L = 99,640,094,833`**, `P = 862,977,452,798,115,840`.

## 6. Native points and headline `S ≤ 16n` direct sum

`costs.py` declares 33 instances `(m, D)` spanning `n = 10^9, …, 10^24` (the 31 points of `c4350ed` plus `(30, 11)`
and `(33, 13)`, both strictly within `3 ≤ D ≤ m/2`):

    (16,5) (20,7) (23,5) (23,9) (27,11) (29,5) (29,7) (30,11) (32,13) (33,9) (33,13) (35,15) (36,9)
    (36,15) (40,17) (41,11) (41,17) (43,13) (45,19) (46,13) (51,15) (52,23) (53,17) (53,23) (56,17)
    (56,25) (60,19) (61,27) (64,21) (65,29) (66,21) (70,23) (74,25)

The two headline native points are:
- **`m30D11`** (`m = 30, D = 11, r = 5`): `n0 = 1,790,027,366,400`, `S = 35,184,372,088,832`,
  `R = B = 146,596`, `U = C_a = 4,803,657,728`, `G_A = 98`, `G_P = 348,230,767,149,056`, `C_q = 30`,
  `G_Q = 5,862`, `G_R = 19,217,080,631`.
- **`m33D13`** (`m = 33, D = 13, r = 6`): `n0 = 18,781,517,905,920`, `S = 281,474,976,710,656`,
  `R = B = 1,149,017`, `U = C_a = 37,650,989,056`, `G_A = 107`, `G_P = 3,117,239,272,669,184`, `C_q = 33`,
  `G_Q = 8,189`, `G_R = 150,622,715,088`.

Under the nominated `rules.md` §5.3 direct sum **`4·m30D11 + 5·m33D13`** (`4·n_X + 5·n_Y = 101,067,698,995,200 ≥ 10^{14}`),
exact scored costs at `n = 10^{14}` within `S ≤ 16n` are:

- **`W = 207,469,577,119`** (**−10.26%** below `m35D15` `231,200,038,990` within `S ≤ 16n`)
- **`S = 1,548,112,371,908,608`** (`15.4811n ≤ 16n`)
- **`C = 207,469,576,255`**
- **`L = 829,981,912,825`**
- **`P = 18,527,231,803,850,752`** (`185.27n`).

## 7. Relation to published work

- **Source.** The base polynomial evaluation framework is Henzinger and Ragavan, *Two-Server Private Information
  Retrieval in Sublinear Time and Quasilinear Space* (EUROCRYPT 2026; ePrint 2025/2008), Construction 3.1 / Fig. 3
  with Theorem 3.8 for odd `D`, binary field, truth-table storage, and `w = 32768` copies sharing one query.
- **What is new here.** In the base construction, each server returns the full Hamming ball of radius `r` around
  `q_j` (`V(m, r)` blocks). We exploit the homogeneity of `f` via the mod-2 Euler identity (Lemma 3) to drop a
  query-dependent coordinate `p_0(q_j)` (capped at `m − r − 1` using degree-`D` boundary vanishing, Lemma 4),
  reducing the server's read set from `V(m, r)` to `V(m − 1, r)` blocks — cutting `W`, `C`, and `L` simultaneously
  by `C(m − 1, r − 1) / V(m, r) ≈ r / m` (`−11.84%` at `m = 41, D = 11`, `−15.67%` at `m = 37, D = 13`, and
  `−20.43%` at `m = 35, D = 15`), with a compact `O(m)` server circuit (`G_A = 142` at `m = 41, D = 11`) and an
  exact, shared-gate, real-database ODC-free joint two-server reconstruction circuit (`G_beta`, Lemma 5).
