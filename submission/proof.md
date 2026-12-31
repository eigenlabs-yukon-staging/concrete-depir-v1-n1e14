# Zero-Omission Euler Coordinate-Drop (ZO-DROP-$p_0$) + Antipodal-Folded DROP-$p_0$ Hybrid PIR at 4 KiB (`rules.md` rev 6.4)

## 0. Theorem Statements and Exact Headline Parameters

This submission combines **Zero-Omission Euler Coordinate-Drop Finite-Difference Two-Server PIR (`zo-drop-p0-4KiB`)** with **Antipodal-Folded DROP-$p_0$ (`antipodal-drop-p0-4KiB`)** and their `rules.md` §5.3 direct-sum composition to establish a new server-work record inside the $S \le 4n$ storage regime at $n = 10^{14}$ bits:

$$\mathbf{W = 1{,}179{,}095{,}912{,}903} \quad (1.179\text{T}), \qquad \mathbf{S = 397{,}821{,}610{,}131{,}456} \quad (3.9782\,n),$$
$$\mathbf{C = 1{,}126{,}414{,}123{,}103}, \qquad \mathbf{L = 4{,}508{,}212{,}557{,}245}, \qquad \mathbf{P = 5{,}434{,}272{,}664{,}846{,}336}.$$

This improves server work $W$ within $S \le 4n$ by **$-23.27\%$** relative to the validated prior record `ca39858` ($W = 1{,}536{,}770{,}902{,}660$), while simultaneously cutting communication $C$ by **$-26.70\%$** and client work $L$ by **$-26.70\%$**, and achieving **$42.40\times$** lower server work than Half-DB ($W = 50{,}000{,}000{,}024{,}576$).

**Declared parameter range (`costs.py`):**
- `params`: `Theorem A (zo-drop-p0-4KiB): odd integer D >= 5, integer m with D + 2 <= m <= 2*D, w = 32768; Theorem B (antipodal-drop-p0-4KiB): odd integer D >= 5, m = 2*D - 1, w = 32768; Theorem C (zo-ap-mix-4KiB): odd Dz, Da >= 5, Dz + 2 <= mz <= 2*Dz, integers az >= 1, aa >= 1, w = 32768`

Let $V(m, t) = \sum_{s=0}^{\min(m, t)} \binom{m}{s}$ for $t \ge 0$ (and $0$ for $t < 0$).

### Theorem A (`zo-drop-p0-4KiB`)
For every odd integer $D = 2r + 1 \ge 5$ ($r \ge 2$), every integer $m$ with $D + 2 \le m \le 2D$ (setting $k = m - D \ge 2$, $p_0^{\mathrm{cap}} = m - r - 1 = k + r$), and $w = 32768$, there is a perfectly correct, perfectly private two-server PIR scheme for $n_0 = w\binom{m}{D}$ bits with identical per-server quantities ($j \in \{1, 2\}$):
- $S_j = w\,V(m, k)$, $R_j = B_j = V(m - 1, r)$, $U_j = C_{a,j} = w\,V(m - 1, r)$, $C_{q,j} = m$,
- $G_{A,j} = \mathrm{GA}_{\mathrm{zo}}(m, D)$ (§2.2), $G_{P,j} = w \cdot D \cdot V(m, k - 1)$ (§2.1),
- $G_Q = U(m, k) + m$ (§2.3), $G_R = G_{\beta,\mathrm{zo}}(m, D) + w(4 V(m - 1, r) - 1) + 3(w - 1)$ (§2.4).

Exact values at the two headline `ZO` instances:

| Quantity | `ZO34D17` ($m=34, D=17, k=17, r=8$) | `ZO32D17` ($m=32, D=17, k=15, r=8$) |
|---|---|---|
| $n_0$ | $76{,}467{,}608{,}616{,}960$ | $18{,}537{,}602{,}088{,}960$ |
| $S_j$ | $319{,}708{,}781{,}019{,}136$ | $60{,}520{,}643{,}067{,}904$ |
| $R_j = B_j$ | $19{,}548{,}046$ | $11{,}460{,}949$ |
| $U_j = C_{a,j}$ | $640{,}550{,}371{,}328$ | $375{,}552{,}376{,}832$ |
| $G_{A,j}$ | $35{,}703{,}349{,}091$ | $16{,}978{,}440{,}366$ |
| $G_{P,j}$ | $4{,}135{,}099{,}930{,}836{,}992$ | $713{,}711{,}696{,}642{,}048$ |
| $C_{q,j}$ | $34$ | $32$ |
| $G_Q$ | $9{,}362$ | $7{,}596$ |
| $G_R$ | $2{,}563{,}672{,}343{,}768$ | $1{,}503{,}068{,}383{,}954$ |

### Theorem B (`antipodal-drop-p0-4KiB`, self-contained)
For every odd $D = 2r + 1 \ge 5$, $m = 2D - 1 = 4r + 1$, and $w = 32768$, antipodal folding ($S_j = w\,2^{m-1}$) avoids combinadic ranking on the server ($G_{A,j} = 54$ if $r = 2$ else $32r - 5$) while retaining $R_j = B_j = V(m - 1, r)$, $G_{P,j} = w\,Z(m, D)$, $G_Q = U(m, D - 1) + m$, and $G_R = G_{\beta,\mathrm{zo}}(m, D) + w(4 V(m - 1, r) - 1) + 3(w - 1)$.
- At **`AP29D15`** ($m = 29, D = 15, r = 7$): $n_0 = 2{,}541{,}445{,}447{,}680$, $S_j = 8{,}796{,}093{,}022{,}208$, $R_j = B_j = 1{,}683{,}218$, $U_j = C_{a,j} = 55{,}155{,}687{,}424$, $G_{A,j} = 219$, $G_{P,j} = 93{,}819{,}713{,}617{,}920$, $C_{q,j} = 29$, $G_Q = 5{,}598$, $G_R = 220{,}735{,}903{,}091$.

### Theorem C (`zo-ap-mix-4KiB`)
For odd $D_z, D_a \ge 5$, $D_z + 2 \le m_z \le 2 D_z$, and integers $a_z \ge 1, a_a \ge 1$, the `rules.md` §5.3 direct sum $a_z \cdot \mathrm{ZO}(m_z, D_z) \oplus a_a \cdot \mathrm{AP}(2D_a - 1, D_a)$ using canonical reference circuits $D, E, M$ is perfectly correct and perfectly private for $n_{\mathrm{mix}} = a_z n_z + a_a n_a$ bits.
- At **`ZO32D17_AP29D15_1_2`** ($1 \times \mathrm{ZO32D17} \oplus 2 \times \mathrm{AP29D15}$):
  - $n_0 = 23{,}620{,}492{,}984{,}320$, $S_j = 78{,}112{,}829{,}112{,}320$, $R_j = B_j = 14{,}827{,}385$, $U_j = C_{a,j} = 485{,}863{,}751{,}680$, $G_{A,j} = 16{,}978{,}440{,}804$, $G_{P,j} = 901{,}351{,}123{,}877{,}888$, $C_{q,j} = 61$.
  - $D(n_{\mathrm{mix}}, n_{\mathrm{ZO32}}) = 72$, $E(n_{\mathrm{mix}}, n_{\mathrm{ZO32}}) = 49$, $D(n_{\mathrm{mix}}, n_{\mathrm{AP29}}) = 280$, giving $G_Q = 7{,}596 + 5{,}598 + 72 + 49 + 280 = 13{,}595$.
  - $\mathrm{Sel}(\mathrm{AP29D15}, 2) = 2 \cdot 220{,}735{,}903{,}091 + 3 = 441{,}471{,}806{,}185$, giving $G_R = 1{,}503{,}068{,}383{,}954 + 441{,}471{,}806{,}185 + 3 = 1{,}944{,}540{,}190{,}142$.

### Headline Direct Sum at $n = 10^{14}$
Combining $1 \times \mathrm{ZO34D17}$ and $1 \times \mathrm{ZO32D17\_AP29D15\_1\_2}$ via `rules.md` §5.3 (`direct_sum`, $a = 1, b = 1$):
- Coverage: $76{,}467{,}608{,}616{,}960 + 23{,}620{,}492{,}984{,}320 = 100{,}088{,}101{,}601{,}280 \ge 10^{14}$.
- Storage: $S = 319{,}708{,}781{,}019{,}136 + 78{,}112{,}829{,}112{,}320 = 397{,}821{,}610{,}131{,}456 \le 4 \times 10^{14}$ ($3.9782\,n$).
- Server work: $W = 32768 \cdot (19{,}548{,}046 + 14{,}827{,}385) + (35{,}703{,}349{,}091 + 16{,}978{,}440{,}804) = 1{,}179{,}095{,}912{,}903$.
- Communication: $C = (34 + 61) + (640{,}550{,}371{,}328 + 485{,}863{,}751{,}680) = 1{,}126{,}414{,}123{,}103$.
- Client work: $L = 9{,}362 + 13{,}595 + 87 + 59 + 229 + 2{,}563{,}672{,}343{,}768 + 1{,}944{,}540{,}190{,}142 + 3 = 4{,}508{,}212{,}557{,}245$.
- Preprocessing: $P = S + 4{,}135{,}099{,}930{,}836{,}992 + 901{,}351{,}123{,}877{,}888 = 5{,}434{,}272{,}664{,}846{,}336$.

---

## 1. Zero-Omission Euler Coordinate-Drop Theory (`zo-drop-p0-4KiB`)

Let $f(y) = \bigoplus_{|S|=D} x_S \prod_{j \in S} y_j \in \{0, 1\}^w$ be the homogeneous degree-$D$ polynomial over $\mathbb{F}_2^w$. Every $y$ with $|y| < D$ has $f(y) = 0^w$ identically; letting $v = \neg y$ and $k = m - D$, exactly $V(m, k) = \sum_{s=0}^k \binom{m}{s}$ evaluations can be nonzero.

**Why $m = 2D$ and $m = 2D - 2$ unlock $S \le 4n$:**
- In antipodal folding (`ca39858`), $m$ is restricted to odd $m = 2D - 1$ (`AP(33, 17)` covers $38.234\text{T}$ with $S = 140.737\text{T}$, $S/n_0 = 3.681$), forcing two copies of `AP(33, 17)` ($76.468\text{T}$, $W = 0.985\text{T}$) plus ten copies of `AP(29, 15)` ($W = 0.552\text{T}$).
- With zero-omission compression, **`ZO(34, 17)`** ($m = 2D = 34$, $k = 17$) drops all $V(34, 16) = 2^{33} - \frac{1}{2}\binom{34}{17} = 7.423\text{B}$ zero evaluations (`43.2%` of the $2^{34}$ cube!) to store $V(34, 17) = 9.757\text{B}$ blocks ($S = 319.709\text{T}$, $S/n_0 = 4.181$) covering $76.468\text{T}$ bits with **ONE** instance at only $R = V(33, 8) = 19.548\text{M}$ reads ($W_0 = 0.676\text{T}$, **$-31.4\%$** lower than `2 * AP(33, 17)`!!).
- Pairing `ZO(34, 17)` with **`ZO(32, 17)`** ($m = 2D - 2 = 32$, $k = 15$, $S/n_0 = 3.265$, $n_0 = 18.538\text{T}$, $W_0 = 0.393\text{T}$) and **`2 * AP(29, 15)`** ($n_0 = 5.083\text{T}$, $S = 17.592\text{T}$, $W = 0.110\text{T}$) brings total storage back inside $3.9782\,n \le 4.0n$ while slashing total server work to **$1.179\text{T}$**!

### Lemma 1 (LSB-Order Truncated Combinadic Rank Is Strictly In-Bounds)
For $v \in \{0, 1\}^m$ with $1$-bits $0 \le p_0 < p_1 < \dots < p_{|v|-1} \le m - 1$, define
$$\widetilde{\mathrm{rank}}_{\mathrm{lsb}}(v) = \sum_{j=0}^{\min(|v|, k) - 1} V(m - 1 - p_j,\; k - j).$$
On $\{|v| \le k\}$ this is a bijection onto $\{0, \dots, V(m, k) - 1\}$, and for all $v \in \{0, 1\}^m$ it satisfies $0 \le \widetilde{\mathrm{rank}}_{\mathrm{lsb}}(v) \le \sum_{j=0}^{k-1} V(m - 1 - j, k - j) = V(m, k) - 1$, requiring zero overflow-clamping gates.

### Correctness and Privacy
By the mod-$2$ DROP-$p_0$ Euler identity, $x_S = \bigoplus_{j \in \{1, 2\}} \bigoplus_{|E| \le r} \beta_E^{\mathrm{drop}}(q^{(j)}, u_S) f(y_E(q^{(j)}))$ where $y_E(q) = q \oplus \mathrm{shift}_{p_0(q)}(E)$. Masking $\tilde{\beta}_E = \beta_E^{\mathrm{drop}} \wedge \mathbf{1}[|y_E(q)| \ge D]$ zeros out every term with $|y_E| < D$ (where $f(y_E) = 0^w$) and keeps every term with $|y_E| \ge D$ (where $|\neg y_E| \le k$ and Lemma 1 returns exact $f(y_E)$). Both server marginals $q^{(1)}, q^{(2)}$ are uniform on $\{0, 1\}^m$, giving $\varepsilon_c = \varepsilon_p = 0$.

---

## 2. Exact Circuits and Gate Counts

### 2.1 Preprocessing (`build_zo_preprocess_1bit`)
The Pruned Yates Subset Zeta Transform over $\{|y| \ge D\}$ executes exactly $D$ nontrivial XOR gates per stored block with $|y| \ge D + 1$ (one for each of the $D$ most-significant $1$-bits of $y$), yielding exact $G_{P,j} = w \cdot D \cdot V(m, k - 1)$.

### 2.2 Server Answer (`build_zo_answer` and $\mathrm{GA}_{\mathrm{zo}}(m, D)$)
Walking coordinates from LSB $p = 0$ to MSB $p = m - 1$ aligns the ranker with `seen[p]` of DROP-$p_0$:
1. **Shared `zero_q`/`first_q` chain ($2 p_0^{\mathrm{cap}} - 3$ gates):** $\mathrm{zero\_q}[p+1] = \mathrm{zero\_q}[p] \wedge \neg q_p$, $\mathrm{first\_q}[p] = \mathrm{zero\_q}[p] \wedge q_p$ (with $p = 1$ folded into $q_0 \oplus q_1$).
2. **Exact `(zero_q, st_pos)` automaton:** While $\mathrm{zero\_q}[p] = 1$, $v_E[0 \dots p - 1]$ is deterministic with weight $w_{\mathrm{zero}} = p - |E_{\mathrm{pref}}|$; on $\mathrm{first\_q}[p] = 1$ ($p = p_0$), $v_E[p] = 0$ and the state enters $\mathrm{st\_pos}[w_{\mathrm{zero}}]$; once in $\mathrm{st\_pos}$, $v_E[p] \in \{\neg q_p, q_p\}$ depends only on $(p - 1) \in E$. Since $p_0^{\mathrm{cap}} = m - r - 1 = k + r$ identically, $w_{\mathrm{zero}} \ge k$ at $p = p_0^{\mathrm{cap}}$ for every prefix, cleanly terminating `zero_q`.
3. **Incremental $A_j$ and Clean5 Adder:** Each summand $A_j$ has support determined solely by $z_{\mathrm{run}}(E) \in \{0, \dots, p_0^{\mathrm{cap}}\}$, and the sequential Clean5 adder prunes every impossible carry/conjunction via sound $O(m)$ bit-bounds `_bit_bounds_zr(m, k, j, bit, z_run)`.
4. **Exact polynomial-time gate count $\mathrm{GA}_{\mathrm{zo}}(m, D)$:** Phase 1 (`g_zq + g_ts + g_st + g_tk`) and Phase 2 (`g_A`) are closed-form via binomial/antipodal counts; Phase 3 counts high-depth gates (`max_p >= p0_cap`) via symbolic $z_{\mathrm{run}}$ multiplicities and early-finishing gates (`max_p < p0_cap`, e.g., at `ZO(34, 17)` only `(1, 30)` at `max_p = 2` and `(2, 28)` at `max_p = 4`; at `ZO(32, 17)` only `(0, 28)` at `max_p = 2` plus `NOT(q[0])`) via exact sub-trie evaluation `_exact_low_mp_count`. Verified with **`DIFF == 0` and `dead == 0`** on all 7 small cases `(7,5)..(11,7)` and `def_ODC == 0` under `odc_scan.py`.

### 2.3 Client Query (`build_zo_query`) & Reconstruct (`build_zo_reconstruct`)
- Query unranks complement $\neg u_S$ of weight $k = m - D \le m/2$ via the coin-free ODC-irredundant combinadic unranking circuit `build_unrank_circuit(m, k)` plus $m$ XOR/XNOR gates: $G_Q = U(m, k) + m$.
- Reconstruct computes both servers' masked coefficients $\tilde{\beta}_E$ via `add_zo_drop_p0_betas_both` in exact size `G_beta_zo_drop_p0(m, D)` (reusing `seen[i-1]`, the $i_{\mathrm{last},t=1} = p_0^{\mathrm{cap}} + 1$ parity override, and $2 p_0^{\mathrm{cap}}$ terms `qq[i-2]` at $t = 2$), plus $w(4B - 1) + 3(w - 1)$ accumulation and MUX gates.

---

## 3. Verification Summary

Running `python3 submission/costs.py` with `{"mode": "small_case_test"}` executes **80,420** exact checks confirming `DIFF == 0` and `dead == 0` on `Z_zo`, `GA_zo`, `G_beta_zo_drop_p0`, AP `Z`/`GA`, `build_zo_query` across all targets and small cases, end-to-end two-server PIR simulations on `(7,5), (8,5), (9,5), (9,7)` with $w_{\mathrm{rec}} = 4$, and exact reference $D, E$ circuits for the `ZO + AP` composite. Independent `odc_scan.py` scans confirm `total_odc_removable == 0` across all four subcircuits, and `checkers/depir_point.py` confirms all five headline claims.
