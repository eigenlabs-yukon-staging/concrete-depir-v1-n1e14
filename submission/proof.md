# Zero-Omission Euler Coordinate-Drop (ZO-DROP-$p_0$) + Balanced Parity-Split Hybrid Two-Server PIR at 4 KiB (`rules.md` rev 6.4)

## 0. Theorem Statements and Exact Headline Parameters

This submission establishes three self-contained theorems at 4 KiB record width ($w = 32768 = 2^{15}$, $p_w = 15$) and combines them via an explicit `rules.md` §5.3 direct sum to achieve a new concrete server-work record inside the $S \le 2n$ storage regime at $n = 10^{14}$ bits:

$$\mathbf{W = 15{,}823{,}920{,}604{,}225} \quad (15.824\text{T}), \qquad \mathbf{S = 199{,}999{,}999{,}934{,}464} \quad (2.000000\,n),$$
$$\mathbf{C = 15{,}528{,}551{,}743{,}527}, \qquad \mathbf{L = 62{,}429{,}589{,}479{,}547}, \qquad \mathbf{P = 2{,}290{,}855{,}767{,}801{,}856}.$$

This improves server work $W$ within $S \le 2n$ by **$-23.91\%$** relative to the validated prior record `32a029b` ($W = 20{,}796{,}021{,}054{,}031$), by **$-35.39\%$** relative to `832eec9` ($W = 24{,}491{,}352{,}996{,}510$), and by **$3.160\times$** relative to the Half-DB baseline ($W = 50{,}000{,}000{,}024{,}576$).

**Declared parameter range (`costs.py`):**
- `params`: `Theorem A (zo-drop-p0-4KiB): odd integer D >= 5, integer m with D + 2 <= m <= 2*D, w = 32768; Theorem B (parity-split-4KiB): integer k = 1 or k >= 3, w = 32768; Theorem C (parity-split-mix-4KiB): integers a3 >= 1, a1 >= 1, w = 32768`

Let $V(m, t) = \sum_{s=0}^{\min(m, t)} \binom{m}{s}$ for $t \ge 0$ (and $0$ for $t < 0$).

### Theorem A (`zo-drop-p0-4KiB`)
For every odd integer $D = 2r + 1 \ge 5$ ($r \ge 2$), every integer $m$ with $D + 2 \le m \le 2D$ (setting $k = m - D \ge 2$ and $p_0^{\mathrm{cap}} = m - r - 1 = k + r$), and $w = 32768$, there is a perfectly correct, perfectly private two-server PIR scheme for $n_0 = w\binom{m}{D}$ bits with identical per-server costs ($j \in \{1, 2\}$):

| Quantity | Exact formula | Headline `ZO35D21` ($m=35, D=21, k=14, r=10$) |
|---|---|---|
| $n_0$ | $w \binom{m}{D}$ | $76{,}020{,}429{,}619{,}200$ |
| $S_j$ | $w\,V(m, k)$ | $174{,}798{,}583{,}365{,}632$ |
| $R_j = B_j$ | $V(m - 1, r)$ | $208{,}791{,}332$ |
| $U_j = C_{a,j}$ | $w\,V(m - 1, r)$ | $6{,}841{,}674{,}366{,}976$ |
| $G_{A,j}$ | $\mathrm{GA}_{\mathrm{zo}}(m, D)$ (§2.2) | $295{,}167{,}267{,}241$ |
| $G_{P,j}$ | $w \cdot D \cdot V(m, k - 1)$ | $2{,}074{,}341{,}228{,}675{,}072$ |
| $C_{q,j}$ | $m$ | $35$ |
| $G_Q$ | $U(m, k) + m$ | $9{,}887$ |
| $G_R$ | $G_{\beta,\mathrm{zo}}(m, D) + w(4 V(m - 1, r) - 1) + 3(w - 1)$ | $27{,}385{,}468{,}300{,}359$ |
| $\varepsilon_c, \varepsilon_p$ | perfect ($0$), perfect ($0$) | perfect, perfect |

### Theorem B (`parity-split-4KiB`, self-contained)
For $w = 32768$ ($p_w = 15$) and either $k = 1$ or any integer $k \ge 3$, there is a perfectly correct, perfectly private two-server PIR scheme for $n_0 = 2 k w$ bits:
- **$k = 1$ (`P1`, Half-DB):** $n_0 = 65{,}536$, $S_j = 32{,}768$, $R_j = B_j = 1$, $U_j = C_{a,j} = 32{,}768$, $G_{A,j} = 0$, $G_{P,j} = 0$, $C_{q,j} = 0$, $G_Q = 0$, $G_R = 132{,}089$.
- **$k \ge 3$ (`Pk`, Balanced Parity-Split):** $n_0 = 2 k w$, $S_j = (2^k - 1)w$, $R_j = B_j = 2$, $U_j = C_{a,j} = 2w$, $G_{A,j} = 2k - 4$, $G_{P,j} = (2^k - 3)w$, $C_{q,j} = 2(k - 1)$, $G_Q = \mathrm{GQ}_{\mathrm{ps}}(k)$, $G_R = \mathrm{GR}_{\mathrm{ps}}(k, 15)$.
  - For **`P3` ($k = 3$):** $n_0 = 196{,}608$, $S_j = 229{,}376$, $R_j = B_j = 2$, $U_j = C_{a,j} = 65{,}536$, $G_{A,j} = 2$, $G_{P,j} = 163{,}840$, $C_{q,j} = 4$, $G_Q = 5$, $G_R = 264{,}441$.

### Theorem C (`parity-split-mix-4KiB`)
For any integers $a_3 \ge 1, a_1 \ge 1$ and $w = 32768$, the `rules.md` §5.3 direct sum $a_3 \cdot \mathrm{P3} \oplus a_1 \cdot \mathrm{P1}$ is a perfectly correct, perfectly private two-server PIR scheme for $n_{\mathrm{mix}} = a_3 \cdot 196{,}608 + a_1 \cdot 65{,}536$ bits with identical per-server quantities:
- $S_j = 229{,}376\,a_3 + 32{,}768\,a_1$, $R_j = B_j = 2 a_3 + a_1$, $U_j = C_{a,j} = 65{,}536\,a_3 + 32{,}768\,a_1$, $G_{A,j} = 2 a_3$, $G_{P,j} = 163{,}840\,a_3$, $C_{q,j} = 4$,
- $G_Q = 5 + D(n_{\mathrm{mix}}, 196{,}608) + E(n_{\mathrm{mix}}, 196{,}608\,a_3) + D(n_{\mathrm{mix}}, 65{,}536)$ (where $D(n_{\mathrm{mix}}, 65{,}536) = 0$ since $65{,}536 = 2^{16}$),
- $G_R = \mathrm{Sel}(\mathrm{P3}, a_3) + \mathrm{Sel}(\mathrm{P1}, a_1) + 3$, where $\mathrm{Sel}(X, c) = \min(G_{R,X} + 6(c - 1)C_{a,X},\; c\,G_{R,X} + 3(c - 1))$,
- Headline `PSmix_100796748_63508963` ($a_3 = 100{,}796{,}748$, $a_1 = 63{,}508{,}963$):
  $n_0 = 23{,}979{,}570{,}429{,}952$, $S_j = 25{,}201{,}416{,}568{,}832$, $R_j = B_j = 265{,}102{,}459$, $U_j = C_{a,j} = 8{,}686{,}877{,}376{,}512$, $G_{A,j} = 201{,}593{,}496$, $G_{P,j} = 16{,}514{,}539{,}192{,}320$, $C_{q,j} = 4$, $G_Q = 196$, $G_R = 35{,}044{,}121{,}168{,}705$.

### Headline Direct Sum at $n = 10^{14}$
Combining $1 \times \mathrm{ZO35D21}$ and $1 \times \mathrm{PSmix\_100796748\_63508963}$ via `rules.md` §5.3 (`direct_sum`, $a = 1, b = 1$):
- Coverage: $76{,}020{,}429{,}619{,}200 + 23{,}979{,}570{,}429{,}952 = 100{,}000{,}000{,}049{,}152 \ge 10^{14}$.
- Storage: $S = 174{,}798{,}583{,}365{,}632 + 25{,}201{,}416{,}568{,}832 = 199{,}999{,}999{,}934{,}464 \le 2 \times 10^{14}$.
- Server work: $W = 32768 \cdot (208{,}791{,}332 + 265{,}102{,}459) + (295{,}167{,}267{,}241 + 201{,}593{,}496) = 15{,}823{,}920{,}604{,}225$.
- Communication: $C = (35 + 4) + (6{,}841{,}674{,}366{,}976 + 8{,}686{,}877{,}376{,}512) = 15{,}528{,}551{,}743{,}527$.
- Client work: $L = 9{,}887 + 196 + D(10^{14}, n_{\mathrm{ZO}}) + E(10^{14}, n_{\mathrm{ZO}}) + D(10^{14}, n_{\mathrm{PS}}) + 27{,}385{,}468{,}300{,}359 + 35{,}044{,}121{,}168{,}705 + 3 = 62{,}429{,}589{,}479{,}547$.
- Preprocessing: $P = S + 2{,}074{,}341{,}228{,}675{,}072 + 16{,}514{,}539{,}192{,}320 = 2{,}290{,}855{,}767{,}801{,}856$.

---

## 1. Mathematical Basis of Zero-Omission Euler Coordinate-Drop (`zo-drop-p0-4KiB`)

Let $x = (x_S)_{|S| = D} \in (\{0, 1\}^w)^{\binom{m}{D}}$ be the database arranged as $\binom{m}{D}$ 4 KiB records indexed by $D$-element subsets $S \subseteq \{0, \dots, m - 1\}$, where $D = 2r + 1 \ge 5$ is odd and $D + 2 \le m \le 2D$. Define the homogeneous degree-$D$ multilinear polynomial over $\mathbb{F}_2^w$:

$$f(y) = \bigoplus_{\substack{S \subseteq \{0, \dots, m-1\} \\ |S| = D}} x_S \prod_{j \in S} y_j \in \{0, 1\}^w, \qquad y \in \{0, 1\}^m.$$

### 1.1 Zero-Omission Table Compression
For every $y \in \{0, 1\}^m$ with Hamming weight $|y| < D$, no $D$-element subset $S$ satisfies $S \subseteq y$, so $f(y) = 0^w$ identically regardless of the database $x$. Hence only the evaluations on $\{y \in \{0, 1\}^m : |y| \ge D\}$ can be nonzero. Letting $v = \neg y = y \oplus 1^m$ and $k = m - D$, we have $|y| \ge D \iff |v| \le k$. The exact number of potentially nonzero 4 KiB records is therefore

$$|\{y \in \{0, 1\}^m : |y| \ge D\}| = |\{v \in \{0, 1\}^m : |v| \le k\}| = V(m, k) = \sum_{s=0}^{k} \binom{m}{s}.$$

Compared with the full $2^m$-block evaluation table (`DROP-p0`) and even the $2^{m-1}$-block antipodal table ($m = 2D - 1$), storing only the $V(m, k)$ blocks with $|y| \ge D$ achieves $S / n_0 = V(m, k) / \binom{m}{D}$, which reaches $2.2994$ at `ZO(35, 21)` ($k = 14$, vs. $3.681$ at `AP(33, 17)` and $3.265$ at `ZO(32, 17)`).

We index the $V(m, k)$ stored 4 KiB blocks by the **LSB-order combinadic rank** of $v = \neg y$:
for any $v \in \{0, 1\}^m$ with $|v| \le k$, let $0 \le p_0 < p_1 < \dots < p_{|v|-1} \le m - 1$ be the positions of the $1$-bits of $v$ from LSB to MSB, and define

$$\mathrm{rank}_{\mathrm{lsb}}(v) = \sum_{j=0}^{|v|-1} V(m - 1 - p_j,\; k - j).$$

**Lemma 1 (Exact Bijection and Automatic Overflow-Free Property).**
1. On $\{v \in \{0, 1\}^m : |v| \le k\}$, $\mathrm{rank}_{\mathrm{lsb}}$ is a bijection onto $\{0, 1, \dots, V(m, k) - 1\}$.
2. Extend $\mathrm{rank}_{\mathrm{lsb}}$ to *all* $v \in \{0, 1\}^m$ by summing over the first $\min(|v|, k)$ one-bits of $v$ from LSB to MSB:
   $$\widetilde{\mathrm{rank}}_{\mathrm{lsb}}(v) = \sum_{j=0}^{\min(|v|, k) - 1} V(m - 1 - p_j,\; k - j).$$
   Then for **every** $v \in \{0, 1\}^m$ (including $|v| > k$), $0 \le \widetilde{\mathrm{rank}}_{\mathrm{lsb}}(v) \le V(m, k) - 1$.

*Proof.* Relabelling coordinates $p \mapsto m - 1 - p$ converts $\mathrm{rank}_{\mathrm{lsb}}(v)$ into standard MSB-first combinadic rank on weight $\le k$ strings: for $v = 0^m$ the empty sum is $0$; for a string whose first $1$-bit (smallest $p_0$) lies at $p_0 = m - 1 - q$, there are $V(q, k)$ weight-$\le k$ strings strictly below it (with $0$ at all positions $\le p_0$, i.e. supported on the $q$ positions $> p_0$), followed recursively by the remaining $\le k - 1$ ones on $\{p_0 + 1, \dots, m - 1\}$. Since $\sum_{j=0}^{k-1} V(m - 1 - p_j, k - j)$ is maximized when $p_j = j$ for all $0 \le j \le k - 1$, its global maximum over *all* $v \in \{0, 1\}^m$ is
$$\sum_{j=0}^{k-1} V(m - 1 - j, k - j) = V(m, k) - 1,$$
by telescoping the Pascal ball identity $V(q + 1, t) = V(q, t) + V(q, t - 1)$ with $V(m - k, 0) = 1$. Hence $\widetilde{\mathrm{rank}}_{\mathrm{lsb}}(v)$ is strictly in-bounds for all $2^m$ inputs without any overflow detection or clamping gates. $\square$

### 1.2 Euler Coordinate-Drop (DROP-$p_0$) Identity and Zero-Omission Reconstruction
Let $u_S \in \{0, 1\}^m$ be the characteristic vector of the client's target $D$-subset $S$ ($|u_S| = D = 2r + 1$), and let $q^{(1)} \in \{0, 1\}^m$ be uniform random coins with $q^{(2)} = q^{(1)} \oplus u_S$. For each server $j \in \{1, 2\}$ with query $q = q^{(j)}$, define its capped first-one coordinate
$$p_0(q) = \min\big(\{p \in \{0, \dots, p_0^{\mathrm{cap}} - 1\} : q_p = 1\} \cup \{p_0^{\mathrm{cap}}\}\big), \qquad p_0^{\mathrm{cap}} = m - r - 1 = k + r.$$
For each subset $E \subseteq \{0, \dots, m - 2\}$ with $|E| \le r$ (there are $B = V(m - 1, r)$ such subsets), define the shifted evaluation point $y_E(q) = q \oplus \mathrm{shift}_{p_0(q)}(E)$, where $\mathrm{shift}_{p_0}(E)$ flips coordinate $e$ for $e < p_0$ and coordinate $e + 1$ for $e \ge p_0$.

By the mod-$2$ homogeneous-degree Euler identity for odd $D = 2r + 1$ (proven in `c4350ed` and `ca39858`), there exist explicit scalar coefficients $\beta^{\mathrm{drop}}_E(q^{(j)}, u_S) \in \{0, 1\}$ depending only on $(q^{(1)}, \neg u_S, q^{(2)})$ such that for all $x$, all $|u_S| = D$, and all $q^{(1)} \in \{0, 1\}^m$:
$$x_S = \bigoplus_{j \in \{1, 2\}} \bigoplus_{|E| \le r} \beta^{\mathrm{drop}}_E(q^{(j)}, u_S) \cdot f\big(y_E(q^{(j)})\big).$$

Define the **zero-omission indicator** $\mathrm{ge}_E(q) = \mathbf{1}[|y_E(q)| \ge D]$ and set
$$\tilde{\beta}_E(q^{(j)}, u_S) = \beta^{\mathrm{drop}}_E(q^{(j)}, u_S) \wedge \mathrm{ge}_E(q^{(j)}).$$
Whenever $\mathrm{ge}_E(q^{(j)}) = 0$, we have $|y_E(q^{(j)})| < D$, so $f(y_E(q^{(j)})) = 0^w$ and zeroing out $\tilde{\beta}_E$ leaves the sum unchanged. Whenever $\mathrm{ge}_E(q^{(j)}) = 1$, we have $|\neg y_E(q^{(j)})| \le k$, so Lemma 1 guarantees that server $j$'s lookup at address $\widetilde{\mathrm{rank}}_{\mathrm{lsb}}(\neg y_E(q^{(j)}))$ returns the exact record $f(y_E(q^{(j)}))$. When $\mathrm{ge}_E(q^{(j)}) = 0$, server $j$ still reads the valid in-bounds block $\widetilde{\mathrm{rank}}_{\mathrm{lsb}}(\neg y_E(q^{(j)})) \in \{0, \dots, V(m, k) - 1\}$ (maintaining fixed read schedule $R_j = B_j = V(m - 1, r)$ and zero leakage) and the client masks it out via $\tilde{\beta}_E = 0$.

**Privacy:** $q^{(1)}$ is uniform on $\{0, 1\}^m$, and $q^{(2)} = q^{(1)} \oplus u_S$ is also uniform on $\{0, 1\}^m$ independently of $S$. Hence $\varepsilon_p = 0$ (perfect privacy) and $\varepsilon_c = 0$ (perfect correctness).

---

## 2. Exact Circuits and Gate Counts for Theorem A (`zo-drop-p0-4KiB`)

### 2.1 Preprocessing: Pruned Yates Subset Zeta Transform (`build_zo_preprocess_1bit`)
For each of the $w$ bit positions independently, initialize `table[y] = x_y` for $|y| = D$ and `table[y] = ZERO` for $|y| > D$, ignoring all $|y| < D$. For $i = 0, 1, \dots, m - 1$ and every $y$ with $|y| > D$ and $y_i = 1$, update `table[y] <- table[y] ^ table[y ^ (1 << i)]` (a free wire copy when `table[y] == ZERO`, and a single XOR gate when both operands are nonzero).

**Proposition 1 (Exact Preprocessing Gate Count).**
After steps $0, \dots, i - 1$, `table[y]` is nonzero iff $|y| \ge D$ and $|y \cap \{i, \dots, m - 1\}| \le D$. Therefore a nontrivial XOR gate executes at $(i, y)$ iff $|y| \ge D + 1$, $y_i = 1$, and $|y \cap \{i + 1, \dots, m - 1\}| \le D - 1$. For every $y$ with $|y| \ge D + 1$, exactly the $D$ most-significant $1$-bits of $y$ satisfy $|y \cap \{i + 1, \dots, m - 1\}| \le D - 1$. Hence each of the $V(m, k) - \binom{m}{D} = V(m, k - 1)$ stored blocks with $|y| \ge D + 1$ receives exactly $D$ XOR gates per bit:
$$G_{P,j} = w \cdot Z_{\mathrm{zo}}(m, D) = w \cdot D \cdot V(m, k - 1).$$
Verified with `DIFF = 0` and `def_ODC = 0` in `costs.py`.

### 2.2 Server Answer: LSB `(zero_q, st_pos)` DROP-$p_0$ Automaton + Clean5 Ranker (`build_zo_answer`)
For each $E \subseteq \{0, \dots, m - 2\}$ with $|E| \le r$, server $j$ computes the $\lceil \log_2 V(m, k) \rceil$-bit address $\widetilde{\mathrm{rank}}_{\mathrm{lsb}}(\neg y_E(q))$. Walking coordinates from LSB $p = 0$ to MSB $p = m - 1$ aligns the ranker with the direction of $p_0(q)$:

1. **Shared `zero_q` / `first_q` Chain ($2 p_0^{\mathrm{cap}} - 3$ gates):**
   Define $\mathrm{zero\_q}[0] = 1$, $\mathrm{zero\_q}[p + 1] = \mathrm{zero\_q}[p] \wedge \neg q_p$, and $\mathrm{first\_q}[p] = \mathrm{zero\_q}[p] \wedge q_p$ for $0 \le p < p_0^{\mathrm{cap}}$. At $p = 0$, $\mathrm{first\_q}[0] = q_0$ and $\mathrm{zero\_q}[1] = \neg q_0$ (0 gates); at $p = 1$, $\mathrm{first\_q}[1] = \neg q_0 \wedge q_1$ merges directly with $q_0 \wedge \neg q_1$ into $q_0 \oplus q_1$, so $\mathrm{first\_q}[1]$ is never materialized. Thus the chain uses exactly $(p_0^{\mathrm{cap}} - 1) + (p_0^{\mathrm{cap}} - 2) = 2 p_0^{\mathrm{cap}} - 3$ live gates with zero dead wires.

2. **Exact Finite Automaton `(zero_q, st_pos)` on the $E$-Trie (Phase 1):**
   While $\mathrm{zero\_q}[p] = 1$ (no $1$-bit of $q$ seen below $p$), the bits $v_E[0 \dots p - 1]$ are deterministic ($v_E[i] = 1 - E_i$) with exact weight $w_{\mathrm{zero}} = p - |E \cap \{0, \dots, p - 1\}|$.
   - If $q_p = 1$ ($\mathrm{first\_q}[p] = 1$), then $p = p_0(q)$, so $y_E[p] = 1 \implies v_E[p] = 0$ regardless of $E$, and the automaton enters the post-$p_0$ state $\mathrm{st\_pos}[w_{\mathrm{zero}}]$.
   - Once in $\mathrm{st\_pos}[j]$ ($p > p_0(q)$), the bit $v_E[p]$ equals $\neg q_p$ if $p - 1 \notin E$ and $q_p$ if $p - 1 \in E$, completely independent of $p \in E$ and `seen`.
   - **Algebraic cutoff at $p = p_0^{\mathrm{cap}}$:** Because $p_0^{\mathrm{cap}} = m - r - 1 = (m - D) + \frac{D - 1}{2} = k + r$ identically for all $(m, D)$, at $p = p_0^{\mathrm{cap}}$ every prefix $E$ satisfies $w_{\mathrm{zero}} = p_0^{\mathrm{cap}} - |E_{\mathrm{pref}}| \ge k + r - r = k$. Hence $\mathrm{zero\_q}[p_0^{\mathrm{cap}}]$ never enters any state $j < k$ at $p \ge p_0^{\mathrm{cap}}$, and for $p > p_0^{\mathrm{cap}}$ the automaton reduces to pure unshifted weight-tracking on $e = p - 1$.
   - For antipodal prefixes $\{E, \neg E\}$ of length $L \le 2r$, flipping $E$ flips all $L - 1$ coordinates other than $p_0$ on the event $\mathrm{seen}[L - 1] = 1$, giving $\mathrm{st\_pos}(\neg E, j) = \mathrm{st\_pos}(E, (L - 1) - j)$ and sharing all paired transition/state gates automatically in `Circuit.memo`.

3. **Incremental Bit-Slice Accumulator $A_j[\mathrm{bit}]$ (Phase 2) and Clean5 Range-Aware Adder (Phase 3):**
   At each step $p$, letting $\mathrm{pos} = m - 1 - p$, the event $\mathrm{tk}_p(j)$ that the $(j + 1)$-th $1$-bit of $v_E$ occurs at $p$ is XORed into $A_j[\mathrm{bit}]$ for all $\mathrm{bit}$ with $(V(\mathrm{pos}, k - j) \gg \mathrm{bit}) \bmod 2 = 1$ (since the events $\{\mathrm{tk}_p(j)\}_{p}$ are pairwise disjoint for each $j$, OR reduces to XOR). Letting $z_{\mathrm{run}}(E) = \min(\{p < p_0^{\mathrm{cap}} : p \in E\} \cup \{p_0^{\mathrm{cap}}\})$, the support of $A_j$ is $\{0, \dots, m - 1 - j\}$ for $j < z_{\mathrm{run}}$ and $\{0, \dots, m - 2 - j\}$ for $j \ge z_{\mathrm{run}}$. Phase 3 sums $A_{k-1} + A_{k-2} + \dots + A_0$ sequentially from $j = k - 2$ down to $0$ using exact $O(m)$-time sound bit-bounds `_bit_bounds_zr(m, k, j, bit, z_run)` to prune every impossible carry/conjunction (`can_both_1`, `u1_implies_u2`, `can_cout`, `cin_implies_s12`, `cin_disjoint_s12`), using `allow_neg_out=False` in Phases 2–3.

4. **Exact Polynomial-Time Gate Count $\mathrm{GA}_{\mathrm{zo}}(m, D)$:**
   - Phase 1 (`g_zq + g_ts + g_st + g_tk`) is closed-form via binomial and antipodal pair counts $P_{\mathrm{anti}}(L, r) = \frac{1}{2}\sum_{w=\max(0, L-r)}^{\min(L, r)} \binom{L}{w}$.
   - Phase 2 (`g_A`) depends for each $j$ only on the binary flag `has_top = (j < z_run)` and sums exact prefix multiplicities.
   - Phase 3 (`g_add_hi + g_add_lo`) evaluates the exact symbolic adder for each $z_{\mathrm{run}} \in \{0, \dots, p_0^{\mathrm{cap}}\}$; every gate with $\max p \ge p_0^{\mathrm{cap}}$ is multiplied by its exact prefix count $V(\max e - z_{\mathrm{run}}, r - 1)$ (or $V(\max e - p_0^{\mathrm{cap}} + 1, r)$ for $z_{\mathrm{run}} = p_0^{\mathrm{cap}}$), while the tiny set of early-finishing gates with $\max p < p_0^{\mathrm{cap}}$ (e.g. a single `(j=10, bit=11)` position at `ZO(35, 21)` with $z_{\mathrm{run}} \ge 12$, $\le 64$ prefixes) is counted exactly on the prefix sub-trie `_exact_low_mp_count`.
   - Verified with **`DIFF == 0` and `dead == 0`** against the full circuit `build_zo_answer(m, D)` across all 7 small cases `(7,5), (8,5), (9,5), (10,5), (9,7), (10,7), (11,7)` (plus `(8,3), (11,5), (11,9)`), and **`def_ODC == 0`** under `odc_scan.py` on `(7, 5)` and `(8, 5)`.

### 2.3 Client Query (`build_zo_query`)
Given block index $s \in \{0, \dots, \binom{m}{D} - 1\} = \{0, \dots, \binom{m}{k} - 1\}$ (with $k = m - D \le m/2$) and uniform coins $q^{(1)} \in \{0, 1\}^m$, the client unranks the complement indicator $\neg u_S$ of weight $k$ using the validated coin-free ODC-irredundant combinadic unranking circuit `build_unrank_circuit(m, k)` of exact size $U(m, k)$, and outputs $q^{(2)}_j = q^{(1)}_j \oplus (1 \oplus (\neg u_S)_j)$ via $m$ XOR/XNOR gates:
$$G_Q(m, D) = U(m, m - D) + m.$$
Verified with `DIFF == 0` across all 7 small cases and all target parameters (including `(35, 21)` where $U(35, 14) = 9{,}852$, $G_Q = 9{,}887$), and `def_ODC == 0` on `(7, 5)` and `(8, 5)`.

### 2.4 Client Reconstruct (`build_zo_reconstruct`)
The client computes all $2 B = 2 V(m - 1, r)$ masked coefficients $\tilde{\beta}_E(q^{(j)}, u_S) = \beta^{\mathrm{drop}}_E(q^{(j)}, u_S) \wedge \mathrm{ge}_E(q^{(j)})$ jointly via `add_zo_drop_p0_betas_both`:
- The DROP-$p_0$ scalar subcircuit computes $\beta^{\mathrm{drop}}_E$ for both servers in exact gate count `G_beta_drop_p0(m, D)` (valid for all $r \ge 2, m \ge D + 2$ since $p_0^{\mathrm{cap}} = m - r - 1$ and $\mathrm{vp0\_last} = m - r - 3 \ge 2$).
- For each server $j$, the threshold popcount DP `_add_threshold_popcount_opt(c, q, D - r, min(m, D + r), override)` computes $\mathrm{ge}[t] = \mathbf{1}[|q| \ge t]$ for $D - r \le t \le \min(m, D + r)$. Crucially, $i_{\mathrm{last}, t=1} = m - (D - r) + 1 = m - r = p_0^{\mathrm{cap}} + 1$ holds for **every** $(m, D)$:
  - for $2 \le i \le p_0^{\mathrm{cap}}$, `dp[(i, 1)]` equals `seen[i - 1]` (already built in DROP-$p_0$, 0 new gates);
  - at $i = p_0^{\mathrm{cap}} + 1$, `dp[(i, 1)]` is observable only when $|q[0 \dots m - r - 1]| \in \{0, 1\}$, on which OR equals XOR, reusing `q1_pref_mr1` (server 1) and `q1_par ^ (1 ^ (r & 1))` (server 2) with 0 new gates;
  - for $2 \le i \le p_0^{\mathrm{cap}} + 1$ at $t = 2$, `dp[(i - 1, 1)] & q[i - 1] = seen[i - 2] & q[i - 1] = qq[i - 2]` (already built, saving $p_0^{\mathrm{cap}}$ gates per server, $2 p_0^{\mathrm{cap}}$ total).
- Combining $\tilde{\beta}_E$ across all $B$ blocks of width $w$ uses $w(4B - 1)$ AND/XOR gates (`a1[E][c] & b1[E] ^ a2[E][c] & b2[E]` accumulated over $B$ terms), followed by a $w$-to-$1$ binary MUX tree of $3(w - 1)$ gates selecting target bit $c \in \{0, \dots, w - 1\}$:
  $$G_R(m, D) = G_{\beta,\mathrm{zo}}(m, D) + w(4 V(m - 1, r) - 1) + 3(w - 1).$$
Verified with `DIFF == 0`, `dead == 0` on all 7 small cases `(7,5)..(11,7)` and `def_ODC == 0` on `(7, 5)`, `(8, 5)`, `(9, 5)`, `(10, 5)`, and exhaustively on `(9, 7)`.

---

## 3. Balanced Parity-Split (`parity-split-4KiB`) and Composite `PS_mix` (Theorems B & C)

### 3.1 Balanced Parity-Split (Theorem B)
For $k = 1$, Server 1 stores block $0$ and Server 2 stores block $1$ ($S_j = w$, $R_j = 1$, $G_Q = 0$, $G_A = G_P = 0$); Reconstruct selects the requested bit from the $2w$ received bits using a 2D-factored one-hot decoder + MUX tree of exact size $\mathrm{GR}_{\mathrm{ps}}(1, 15) = 132{,}089$.

For $k \ge 3$ ($b = k - 1$), split the $2k$ blocks of $w$ bits into Half 0 ($X^{(0)}_0, \dots, X^{(0)}_{k-1}$) and Half 1 ($X^{(1)}_0, \dots, X^{(1)}_{k-1}$). Server 1 stores all $2^b$ odd-parity linear combinations of Half 0 and all $2^b - 1$ nonzero even-parity combinations of Half 1 ($S_1 = (2^k - 1)w$); Server 2 stores the opposite parity on each half ($S_2 = (2^k - 1)w$). Preprocessing takes $(2^b - 2) + (2^b - 1) = 2^k - 3$ XOR gates per bit ($G_{P,j} = (2^k - 3)w$). On query $(h, \mathrm{pos}, c)$, the client picks uniform $z_0, z_1 \in \{0, 1\}^b$, sets $e^* = e_{\mathrm{pos}}$ (or $0^b$ for $\mathrm{pos} = k - 1$), and sends $(z_0, z_1 \oplus e^*)$ to Server 1 and $(z_0 \oplus e^*, z_1)$ to Server 2 using $\mathrm{GQ}_{\mathrm{ps}}(k) = D_{\mathrm{oh}}^{-}(k) + 2(k - 1)$ gates (for $k = 3$: $D_{\mathrm{oh}}^{-}(3) = 1$, $\mathrm{GQ}_{\mathrm{ps}}(3) = 5$). Each server reads one odd-half block directly (0 gates) and decodes its even-half address via a $(2k - 4)$-gate decrementer (`u - 1` for $u > 0$, wrapping $u = 0$ to an in-bounds dummy slot $2^{b-1} - 1$). Reconstruct masks out the dummy read when the even query is $0^b$ and extracts bit $c$ in exact size $\mathrm{GR}_{\mathrm{ps}}(k, 15)$ (264,441 for $k = 3$). Both marginals are uniform on $\{0, 1\}^{2b}$, giving perfect privacy and perfect correctness.

### 3.2 Direct-Sum Composite `PS_mix(a3, a1)` (Theorem C)
For any integers $a_3 \ge 1, a_1 \ge 1$, applying the `rules.md` §5.3 direct-sum construction to $a_3$ copies of `P3` and $a_1$ copies of `P1` at database size $n_{\mathrm{mix}} = a_3 \cdot 196{,}608 + a_1 \cdot 65{,}536$:
- Indices $i < a_3 \cdot 196{,}608$ address the `P3` bank via $D(n_{\mathrm{mix}}, 196{,}608)$; indices $i \ge a_3 \cdot 196{,}608$ address the `P1` bank via $E(n_{\mathrm{mix}}, a_3 \cdot 196{,}608)$ and $D(n_{\mathrm{mix}}, 65{,}536)$ (wire-only, 0 gates).
- Independent coins are used for `P3` and `P1`, preserving perfect privacy and perfect correctness.
- Every stored bit is read on uniform queries, every message bit is used (`Cq = 4 + 0 = 4`), and all index-routing/selection glue circuits are the canonical `rules.md` §5 reference circuits $D, E, M$.
- At $(a_3, a_1) = (100{,}796{,}748,\; 63{,}508{,}963)$, $D(n_{\mathrm{mix}}, 196{,}608) = 138$, $E(n_{\mathrm{mix}}, a_3 \cdot 196{,}608) = 53$, $D(n_{\mathrm{mix}}, 65{,}536) = 0$, giving $G_Q = 5 + 0 + 138 + 53 + 0 = 196$, and $\mathrm{Sel}(\mathrm{P3}, a_3) = 26{,}655{,}095{,}228{,}109$, $\mathrm{Sel}(\mathrm{P1}, a_1) = 8{,}389{,}025{,}940{,}593$, giving $G_R = 35{,}044{,}121{,}168{,}705$.

---

## 4. Verification Summary

Running `python3 submission/costs.py` with `{"mode": "small_case_test"}` performs **81,773** exact assertions verifying:
1. Exact `Z_zo == D * V(m, m - D - 1)` preprocessing circuits on `(7,5), (8,5), (9,5), (10,5), (9,7)`.
2. Exact `GA_zo == build_zo_answer` (`DIFF == 0`, `dead == 0`) on `(7,5), (8,5), (9,5), (10,5), (9,7), (10,7), (11,7)` and exhaustive functional verification over all $2^m$ queries for $m \le 9$.
3. Exact `G_beta_zo_drop_p0` and `build_zo_reconstruct` (`DIFF == 0`, `dead == 0`) on all 7 small cases.
4. Exact `build_zo_query == Q_zo(m, D)` across all 7 small cases and all 5 target `ZO_PARAMS` (including `(35, 21)`).
5. Full end-to-end two-server PIR simulation (`Preprocess -> Query -> Answer -> Reconstruct`) on `(7,5), (8,5), (9,5), (9,7)` with $w_{\mathrm{rec}} = 4$.
6. Exact `PS_mix` reference `D, E` circuit checks and complete `parity-split-4KiB` verification ($k \in \{1, 3, 4, 5, 6\}$).

Independent `odc_scan.py` scans confirm `total_odc_removable == 0` on `Preprocess`, `Answer`, `Query`, and `Reconstruct` of `zo-drop-p0-4KiB`, and `checkers/depir_point.py` confirms exact match on all 5 claimed headline scores.
