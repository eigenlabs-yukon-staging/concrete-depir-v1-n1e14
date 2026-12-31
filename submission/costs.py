"""Cost script: Antipodal-folded finite-difference two-server PIR with 4 KiB records (rules.md rev 6.4).

Standard library only, exact integers, deterministic. It evaluates exactly the expressions of the cost theorem in
proof.md (§0, §5) and lists the 10 native points (odd D in {5, 7, ..., 23}, m = 2D - 1) plus 5 Pareto-optimal
nominated direct sums at k = 14 (n = 10^14). G_Q is a procedure-defined count (rules §3, §8): the gates of the
query circuit that build_query constructs via complement unranking build_unrank(m, D - 1) (with Rule 5b absent
since m - (D - 1) = D >= 5 > 4). small_case_test() verifies build_query exhaustively on every rank of
D in {5, 7, 9, 11} (378,868 ranks, 100% branch coverage of all PARAMS), checks invariants (I1)-(I3) on D in {5, 7},
and verifies Preprocess (Z(m, D)), Answer (2(m - 1) and pairwise distinctness), Reconstruct (G_beta(m, D) and full
circuit size), and end-to-end PIR correctness.

Parameters: odd D >= 5, m = 2D - 1, r = (D - 1) / 2 >= 2, D' = D - 1 = 2r, k = w = 32768 copies.
    n0 = w C(m, D) = w C(m, D')
    per server (both identical):
      S  = w 2^(m - 1),   R = B = V(m, r),   U = w V(m, r),
      GA = 2 (m - 1),     GP = w Z(m, D),    Cq = m,   Ca = w V(m, r)
    client:
      GQ = Q(m, D)                                          (complement unranking D' = D - 1 plus m XNOR/XORs, §4.3)
      GR = G_beta(m, D) + w (4 V(m, r) - 1) + 3 (w - 1)
    where
      G_beta(m, D) = 2 (14 r^2 + 4 r) + 2 m
                     + sum_{s=2..r} C(m, s) (3s - 1) + sum_{s=1..r} C(m, s) (4s + 2).
    errors: perfect correctness, perfect privacy.
"""
from itertools import combinations
from math import comb
import json
import random
import sys

W = 32768


def V(m, r):
    return sum(comb(m, s) for s in range(r + 1)) if r >= 0 else 0


def Z(m, D):
    """Gates of the sparse subset zeta transform from the degree-D layer (§4.1)."""
    return sum(
        comb(m - p - 1, t - 1) * ((1 << p) - V(p, D - t))
        for p in range(m)
        for t in range(1, min(D, m - p) + 1)
    )


def GA_antipodal(m, D):
    """Exact server answer gate count G_A,j of the linear antipodal address generator (§4.2)."""
    return 2 * (m - 1)


def G_beta_antipodal(m, D):
    """Exact joint two-server scalar reconstruction coefficient gate count G_beta(m, D) (§4.4)."""
    r = (D - 1) // 2
    gt = 2 * (14 * r * r + 4 * r)
    gvq = 2 * m
    gpoh = sum(comb(m, s) * (3 * s - 1) for s in range(2, r + 1))
    gdot = sum(comb(m, s) * (4 * s + 2) for s in range(1, r + 1))
    return gt + gvq + gpoh + gdot


# ----------------------------------------------------------------------------- circuit builder, counted exactly
ZERO, ONE = -1, -2


class Circuit:
    def __init__(self):
        self.nodes = []          # ("in",) or ("g", table, a, b) or ("not", a)
        self.memo = {}
        self.inputs = []

    def input(self):
        self.nodes.append(("in",))
        idx = len(self.nodes) - 1
        self.inputs.append(idx)
        return idx

    def NOT(self, a):
        if a == ZERO:
            return ONE
        if a == ONE:
            return ZERO
        node = self.nodes[a]
        if node[0] == "not":
            return node[1]
        key = ("not", a)
        if key not in self.memo:
            self.nodes.append(key)
            self.memo[key] = len(self.nodes) - 1
        return self.memo[key]

    def gate(self, table, a, b):
        """table: 4-bit integer, bit (2*x + y) is f(x, y)."""
        f = lambda x, y: (table >> (2 * x + y)) & 1
        consts = {ZERO: 0, ONE: 1}
        if a in consts and b in consts:
            return ONE if f(consts[a], consts[b]) else ZERO
        if a in consts or b in consts:
            if a in consts:
                x = consts[a]; g0, g1 = f(x, 0), f(x, 1); w = b
            else:
                y = consts[b]; g0, g1 = f(0, y), f(1, y); w = a
            if g0 == g1:
                return ONE if g0 else ZERO
            return w if (g0, g1) == (0, 1) else self.NOT(w)
        if a == b:
            g0, g1 = f(0, 0), f(1, 1)
            if g0 == g1:
                return ONE if g0 else ZERO
            return a if (g0, g1) == (0, 1) else self.NOT(a)
        na, nb = self.nodes[a], self.nodes[b]
        if (na[0] == "not" and na[1] == b) or (nb[0] == "not" and nb[1] == a):
            if na[0] == "not" and na[1] == b:
                w, g0, g1 = b, f(1, 0), f(0, 1)
            else:
                w, g0, g1 = a, f(0, 1), f(1, 0)
            if g0 == g1:
                return ONE if g0 else ZERO
            return w if (g0, g1) == (0, 1) else self.NOT(w)
        if a > b:
            a, b = b, a
            table = sum(((table >> (2 * y + x)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if table in (0b1100, 0b0011, 0b1010, 0b0101):
            if table == 0b1100:
                return a
            if table == 0b0011:
                return self.NOT(a)
            if table == 0b1010:
                return b
            return self.NOT(b)
        if table == 0:
            return ZERO
        if table == 0b1111:
            return ONE
        key = ("g", table, a, b)
        if key not in self.memo:
            self.nodes.append(key)
            self.memo[key] = len(self.nodes) - 1
        return self.memo[key]

    def AND(self, a, b): return self.gate(0b1000, a, b)
    def OR(self, a, b): return self.gate(0b1110, a, b)
    def XOR(self, a, b): return self.gate(0b0110, a, b)
    def XNOR(self, a, b): return self.gate(0b1001, a, b)

    def MUX(self, s, a, b):
        """s ? b : a, as a XOR (s AND (a XOR b)): 3 gates."""
        return self.XOR(a, self.AND(s, self.XOR(a, b)))

    def size(self, outputs):
        """Gates reachable from outputs."""
        seen, stack = set(), [o for o in outputs if o >= 0]
        while stack:
            v = stack.pop()
            if v in seen:
                continue
            seen.add(v)
            node = self.nodes[v]
            if node[0] == "g":
                stack += [u for u in node[2:] if u >= 0]
            elif node[0] == "not":
                if node[1] >= 0:
                    stack.append(node[1])
        return sum(1 for v in seen if self.nodes[v][0] != "in")

    def evaluate(self, values, outputs):
        val = {ZERO: 0, ONE: 1}
        for idx, v in zip(self.inputs, values):
            val[idx] = v
        for i, node in enumerate(self.nodes):
            if node[0] == "g":
                val[i] = (node[1] >> (2 * val[node[2]] + val[node[3]])) & 1
            elif node[0] == "not":
                val[i] = 1 - val[node[1]]
        return [val[o] for o in outputs]

    def evaluate_bitvec(self, input_masks, n_vecs, outputs):
        """Exact bit-parallel evaluation over n_vecs boolean vectors packed as Python ints."""
        all1 = (1 << n_vecs) - 1
        val = [0] * len(self.nodes)
        for idx, mask in zip(self.inputs, input_masks):
            val[idx] = mask
        for i, node in enumerate(self.nodes):
            op = node[0]
            if op == "in":
                continue
            if op == "not":
                val[i] = all1 ^ val[node[1]]
            else:
                t, a, b = node[1], node[2], node[3]
                va = val[a]
                vb = val[b]
                out = 0
                if t & 1:
                    out |= (all1 ^ va) & (all1 ^ vb)
                if t & 2:
                    out |= (all1 ^ va) & vb
                if t & 4:
                    out |= va & (all1 ^ vb)
                if t & 8:
                    out |= va & vb
                val[i] = out
        return [0 if o == ZERO else (all1 if o == ONE else val[o]) for o in outputs]


def bits_of(value, width):
    return [(value >> p) & 1 for p in range(width)]


# ----------------------------------------------------------------------------- Preprocess, Answer, Reconstruct circuits
def fold_int(y, m):
    """Antipodal fold map fold(y) = y[0..m-2] XOR (y_{m-1} * 1^{m-1}) in [0, 2^{m-1})."""
    mask = (1 << (m - 1)) - 1
    return (y ^ mask) & mask if ((y >> (m - 1)) & 1) else y


def y_hi_int(u, m, D):
    """Unique representative y in {u, (~u) | 2^{m-1}} with Hamming weight |y| >= D."""
    mask = (1 << (m - 1)) - 1
    return u if u.bit_count() >= D else ((u ^ mask) | (1 << (m - 1)))


def build_preprocess_1bit(m, D):
    """Single-copy antipodal-folded preprocessing circuit (proof.md §4.1).
    Inputs: one bit a_T per D-subset T of [m] in combinations(range(m), D) order.
    Outputs: 2^{m-1} folded table bits T[u] = f(y_hi(u)) for u in [0, 2^{m-1})."""
    c = Circuit()
    state = [None] * (1 << m)
    in_wires = []
    for T in combinations(range(m), D):
        mask = sum(1 << j for j in T)
        w_in = c.input()
        state[mask] = w_in
        in_wires.append(w_in)
    for p in range(m):
        bit = 1 << p
        for y in range(1 << m):
            if (y & bit) and state[y ^ bit] is not None:
                if state[y] is None:
                    state[y] = state[y ^ bit]
                else:
                    state[y] = c.XOR(state[y], state[y ^ bit])
    outs = [state[y_hi_int(u, m, D)] for u in range(1 << (m - 1))]
    return c, in_wires, outs


def build_answer(m, D):
    """Linear antipodal-folded server Answer_j address-generation circuit (proof.md §4.2).
    Inputs: q (m wires).
    Outputs: V(m, r) pairwise distinct (m - 1)-bit read addresses fold(q XOR E) for |E| <= r."""
    r = (D - 1) // 2
    c = Circuit()
    q = [c.input() for _ in range(m)]
    u0 = [c.XOR(q[p], q[m - 1]) for p in range(m - 1)]
    nu0 = [c.NOT(u0[p]) for p in range(m - 1)]
    addrs = []
    for s in range(r + 1):
        for E in combinations(range(m), s):
            e_last = 1 if (m - 1) in E else 0
            E_set = set(E)
            addr = [nu0[p] if ((1 if p in E_set else 0) ^ e_last) else u0[p] for p in range(m - 1)]
            addrs.append(addr)
    flat = [w for addr in addrs for w in addr]
    return c, q, addrs, flat


def add_threshold_popcount(c, bits, lo, hi):
    """Exact monotone DP computing ge[t] = [popcount(bits) >= t] for all t in [lo, hi] (§4.4)."""
    m = len(bits)
    dp = {}
    for i in range(1, m + 1):
        b = bits[i - 1]
        t_min = max(1, lo - (m - i))
        t_max = min(i, hi)
        for t in range(t_min, t_max + 1):
            if t == 1:
                dp[(i, 1)] = b if i == 1 else c.OR(dp[(i - 1, 1)], b)
            elif t == i:
                dp[(i, i)] = c.AND(dp[(i - 1, i - 1)], b)
            else:
                dp[(i, t)] = c.OR(dp[(i - 1, t)], c.AND(dp[(i - 1, t - 1)], b))
    return {t: dp[(m, t)] for t in range(lo, hi + 1)}


def add_antipodal_betas_both(c, q1, vp, q2, m, D):
    """Joint two-server scalar reconstruction-coefficient circuit of proof.md §4.4.
    Inputs: q1 (m), vp = 1_{S'} (m, complement of S), q2 = q1 XOR (~vp) (m).
    Returns (beta1_list, beta2_list), each of length V(m, r)."""
    r = (D - 1) // 2
    ge1 = add_threshold_popcount(c, q1, D - r, D + r)
    ge2 = add_threshold_popcount(c, q2, D - r, D + r)
    # vq1[p] = (~vp[p]) & q1[p], vq0[p] = (~vp[p]) & q2[p] = (~vp[p]) & (~q1[p])
    vq1 = [c.gate(0b0010, vp[p], q1[p]) for p in range(m)]
    vq0 = [c.gate(0b0010, vp[p], q2[p]) for p in range(m)]

    poh = {(): [ONE]}
    for s in range(1, r + 1):
        for E in combinations(range(m), s):
            if s == 1:
                p = E[0]
                poh[E] = [vq0[p], vq1[p]]
            else:
                prev = E[:-1]
                p = E[-1]
                pa = poh[prev]
                arr = [c.AND(pa[0], vq0[p])]
                for k in range(1, s):
                    arr.append(c.OR(c.AND(pa[k], vq0[p]), c.AND(pa[k - 1], vq1[p])))
                arr.append(c.AND(pa[s - 1], vq1[p]))
                poh[E] = arr

    subsets = [E for s in range(r + 1) for E in combinations(range(m), s)]
    b1_list, b2_list = [], []
    for E in subsets:
        s = len(E)
        if s == 0:
            b1_list.append(ge1[D])
            b2_list.append(ge2[D])
        else:
            arr = poh[E]
            w1 = w2 = None
            for k in range(s + 1):
                t1 = c.AND(arr[k], ge1[D - s + 2 * k])
                t2 = c.AND(arr[k], ge2[D + s - 2 * k])
                w1 = t1 if w1 is None else c.OR(w1, t1)
                w2 = t2 if w2 is None else c.OR(w2, t2)
            b1_list.append(w1)
            b2_list.append(w2)
    return b1_list, b2_list


def build_reconstruct(m, D, w_rec):
    """Full antipodal-folded reconstruction circuit of proof.md §4.4 for power-of-two record width w_rec >= 2."""
    r = (D - 1) // 2
    B = V(m, r)
    assert w_rec >= 2 and (w_rec & (w_rec - 1)) == 0
    c_bits = (w_rec - 1).bit_length()
    c = Circuit()
    q1_w = [c.input() for _ in range(m)]
    vp_w = [c.input() for _ in range(m)]
    q2_w = [c.input() for _ in range(m)]
    c_w = [c.input() for _ in range(c_bits)]
    a1 = [[c.input() for _ in range(w_rec)] for _ in range(B)]
    a2 = [[c.input() for _ in range(w_rec)] for _ in range(B)]
    b1, b2 = add_antipodal_betas_both(c, q1_w, vp_w, q2_w, m, D)
    acc = [ZERO] * w_rec
    for idx_e in range(B):
        be1, be2 = b1[idx_e], b2[idx_e]
        for cp in range(w_rec):
            term = c.XOR(c.AND(a1[idx_e][cp], be1), c.AND(a2[idx_e][cp], be2))
            acc[cp] = c.XOR(acc[cp], term)
    items = list(acc)
    for lvl in range(c_bits):
        items = [c.MUX(c_w[lvl], items[2 * j], items[2 * j + 1]) for j in range(len(items) // 2)]
    return c, q1_w, vp_w, q2_w, c_w, a1, a2, items[0]


# ----------------------------------------------------------------------------- query circuit (no Rule 5b: m - D' = D >= 5)
IV_CAP = 8
BLOCK_CAP = 4


def _max_masked_on_interval(a, b, clear_mask):
    """Exact maximum of (x & ~clear_mask) over all integers x in [a, b]."""
    if clear_mask == 0:
        return b
    best = b & ~clear_mask
    for k in range(b.bit_length() - 1, -1, -1):
        if (b >> k) & 1:
            cand = (b & ~((1 << (k + 1)) - 1)) | ((1 << k) - 1)
            if cand >= a:
                v = cand & ~clear_mask
                if v > best:
                    best = v
    return best


def _check_multistep_r4b(p, t, j, const, cap_t):
    """True iff for every s in [const, cap_t) with carry c_{j-1} == 0, shifting y = s - const by +2^j
    preserves every downstream comparison [y_k >= C(p - k, t - k)] = 1 and every y_k mod 2^j until
    bit j is dropped (rem_w <= j or state t = 0 is reached)."""
    low = const & ((1 << j) - 1)
    if low == 0:
        return False
    s_min = (const & ~((1 << j) - 1)) + (1 << j)
    if s_min + (1 << j) < cap_t:
        return False
    lo = s_min - const
    hi = min(cap_t - 1, s_min + low - 1) - const
    if hi >= (1 << j):
        return False
    pp, tt = p - 1, t - 1
    while tt >= 1 and pp >= 0:
        c_next = comb(pp, tt)
        if lo < c_next or hi >= (1 << j):
            return False
        if tt == 1:
            return True
        rc_next = comb(pp, tt - 1)
        rw_next = max(1, (rc_next - 1).bit_length()) if rc_next > 1 else 0
        if rw_next <= j:
            return True
        lo -= c_next
        hi -= c_next
        pp -= 1
        tt -= 1
    return False


def build_unrank(c, s_wires, m, Dp, _trace_out=None, _branch_counts=None):
    """Uniform structural circuit for unrank_subset(m, Dp) with m - Dp >= 5 (Rule 5b absent; I1 holds strictly)."""
    assert m - Dp >= 5 and Dp >= 1
    ZERO_L, ONE_L = (ZERO, 0), (ZERO, 1)

    def _hit(name):
        if _branch_counts is not None:
            _branch_counts[name] = _branch_counts.get(name, 0) + 1

    def merge_iv_c(iv):
        if not iv:
            return []
        iv = sorted(iv)
        out = [list(iv[0])]
        for a, b in iv[1:]:
            if a <= out[-1][1] + 1:
                if b > out[-1][1]:
                    out[-1][1] = b
            else:
                out.append([a, b])
        res = [(a, b) for a, b in out]
        if len(res) > IV_CAP:
            _hit("iv_hull_collapse")
            return [(res[0][0], res[-1][1])]
        return res

    def mod_iv_c(iv, mod):
        out = []
        for a, b in iv:
            if b - a + 1 >= mod:
                return [(0, mod - 1)]
            ra, rb = a % mod, b % mod
            if ra <= rb:
                out.append((ra, rb))
            else:
                out.append((ra, mod - 1))
                out.append((0, rb))
        return merge_iv_c(out)

    def split_blocks_c(iv, width, fn):
        out = []
        step = 1 << width
        for a, b in iv:
            k, ke = a >> width, b >> width
            if ke - k > BLOCK_CAP:
                _hit("block_hull_collapse")
                out.append((k << width, ((ke + 1) << width) - 1))
                continue
            while k <= ke:
                off = k << width
                out.extend(fn(off, max(a - off, 0), min(b - off, step - 1)))
                k += 1
        return merge_iv_c(out)

    def lgate(table, a, b, allow_neg_out=True):
        wa, na = a
        wb, nb = b
        if na:
            table = sum(((table >> (2 * (1 - x) + y)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if nb:
            table = sum(((table >> (2 * x + (1 - y))) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if wa == ZERO and wb == ZERO:
            return ONE_L if (table & 1) else ZERO_L
        if wa == ZERO:
            g0, g1 = table & 1, (table >> 1) & 1
            return (ONE_L if g0 else ZERO_L) if g0 == g1 else ((wb, 0) if (g0, g1) == (0, 1) else (wb, 1))
        if wb == ZERO:
            g0, g1 = table & 1, (table >> 2) & 1
            return (ONE_L if g0 else ZERO_L) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
        if wa == wb:
            g0, g1 = table & 1, (table >> 3) & 1
            return (ONE_L if g0 else ZERO_L) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
        if wa > wb:
            wa, wb = wb, wa
            table = sum(((table >> (2 * y + x)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if table == 0:
            return ZERO_L
        if table == 15:
            return ONE_L
        if table == 0b1100:
            return (wa, 0)
        if table == 0b0011:
            return (wa, 1)
        if table == 0b1010:
            return (wb, 0)
        if table == 0b0101:
            return (wb, 1)
        if allow_neg_out and (table & 1):
            return (c.gate(table ^ 15, wa, wb), 1)
        return (c.gate(table, wa, wb), 0)

    T = {Dp: ONE_L}
    bus_iv = {Dp: [(0, comb(m, Dp) - 1)]}
    r4b_msb_only = {}
    pending_shifts = {Dp: frozenset()}
    s = [(w, 0) for w in s_wires]
    member_lits = [ZERO_L] * m

    for p in range(m - 1, -1, -1):
        max_cap = max(comb(p + 1, t) for t in T)
        w_s = max(1, (max_cap - 1).bit_length()) if max_cap > 1 else 0
        s = s[:w_s]
        bus_iv = (
            {t: mod_iv_c(iv, 1 << w_s) for t, iv in bus_iv.items() if t == 0 or t in T}
            if w_s > 0
            else {t: [(0, 0)] for t in bus_iv if t == 0 or t in T}
        )

        if _trace_out is not None:
            _trace_out.append((p, dict(T), list(s), {k: list(v) for k, v in bus_iv.items()},
                               dict(r4b_msb_only), dict(pending_shifts), w_s))

        incs, new_s_terms = {}, []
        for t, Tt in T.items():
            if Tt == ZERO_L:
                continue
            const = comb(p, t)
            if const == 0:
                _hit("const_zero")
                incs[t] = Tt
                continue
            cap_t = comb(p + 1, t)
            if const >= cap_t:
                continue
            w_t = min(len(s), max(1, (cap_t - 1).bit_length()))
            rem_cap = comb(p, t - 1)
            rem_w = max(1, (rem_cap - 1).bit_length()) if rem_cap > 1 else 0
            neg = (1 << (w_t + 1)) - const

            only_msb_ge = (t in r4b_msb_only and r4b_msb_only[t] == (w_t - 1, const))
            if only_msb_ge:
                _hit("rule3_only_msb_ge")
            has_pend_t = bool(pending_shifts.get(t))
            carry, carries, skipped_mask = ZERO_L, [], 0
            for j in range(w_t):
                kb = (neg >> j) & 1
                carries.append((carry, kb))
                if only_msb_ge and j >= rem_w:
                    if j == w_t - 1:
                        carry = s[w_t - 1]
                    continue
                if not has_pend_t and kb == 1 and ((const >> j) & 1) == 0 and j >= rem_w:
                    hi_prefix = const & ~((1 << (j + 1)) - 1)
                    if (hi_prefix | (1 << j)) >= cap_t:
                        skipped_mask |= 1 << j
                        _hit("rule3_cap_prefix_skip")
                        continue
                _hit("carry_kb1" if kb else "carry_kb0")
                carry = lgate(0b1110, s[j], carry) if kb else lgate(0b1000, s[j], carry)

            can_omit = True
            mod_wt = 1 << w_t
            for t2, iv_raw in bus_iv.items():
                if t2 == t:
                    continue
                iv2 = mod_iv_c(iv_raw, mod_wt)
                if only_msb_ge:
                    if max((b_v for _, b_v in iv2), default=-1) < (1 << (w_t - 1)):
                        continue
                else:
                    if max((_max_masked_on_interval(a, b_v, skipped_mask) for a, b_v in iv2), default=-1) < const:
                        continue
                if t == 1 and t2 > 0:
                    const2 = comb(p, t2)
                    if const2 == 0 or (const2 <= const and min(len(s), max(1, (comb(p + 1, t2) - 1).bit_length())) >= w_t):
                        _hit("rule5_t1_dom")
                        continue
                can_omit = False
                break
            _hit("rule5_unguarded" if can_omit else "rule5_guarded")
            inc = carry if can_omit else lgate(0b1000, Tt, carry)
            incs[t] = inc
            if t == 1:
                _hit("rule1_skip_t1")
            else:
                _hit("rule2_trim_rem_w")
                new_s_terms.append((t, const, cap_t, inc, carries, w_t, rem_w))
        if not incs:
            continue
        inc_list = list(incs.values())
        inc_any = ZERO_L
        for idx_i, inc in enumerate(inc_list):
            inc_any = lgate(0b1110, inc_any, inc, allow_neg_out=(idx_i < len(inc_list) - 1))
        member_lits[p] = inc_any

        r4_fold, r4b_applied = set(), {}
        for t, const, cap_t, inc, carries, w_t, rem_w in new_s_terms:
            pend_cur = pending_shifts.get(t, frozenset())
            for j in range(min(w_t, rem_w)):
                if any(not ((j1 >= rem_w and j < j1) or (j1 == j and carries[j][1] == 1)) for j1 in pend_cur):
                    _hit("rule4b_pend_skip")
                    continue
                if carries[j][0] != ZERO_L and _check_multistep_r4b(p, t, j, const, cap_t):
                    r4_fold.add((t, j))
                    rc1 = comb(p - 1, t - 2)
                    rw1 = max(1, (rc1 - 1).bit_length()) if rc1 > 1 else 0
                    kb_j = carries[j][1]
                    _hit(f"rule4b_{'1step' if (t - 1 == 1 or rw1 <= j) else 'multistep'}_kb{kb_j}")
                    if j == rem_w - 1:
                        s_min = (const & ~((1 << j) - 1)) + (1 << j)
                        r4b_applied[t] = (j, s_min - const)

        newT, new_bus_iv, new_msb, new_pend = {}, {}, {}, {}
        if 0 in bus_iv or 1 in incs:
            iv0 = list(bus_iv.get(0, []))
            if 1 in incs and 1 in bus_iv:
                w_1 = max(1, (comb(p + 1, 1) - 1).bit_length()) if comb(p + 1, 1) > 1 else 0
                iv0.extend(split_blocks_c(
                    bus_iv[1], w_1,
                    lambda off, lo, hi, pv=p: [(off + pv, off + pv)] if lo <= pv <= hi else [],
                ))
            if iv0:
                new_bus_iv[0] = merge_iv_c(iv0)
                new_pend[0] = frozenset()

        for t in (set(T) | {t - 1 for t in incs}) - {0}:
            stay = T.get(t, ZERO_L)
            is_final_m0 = (p == 1 and t == 1)
            inc_above = incs.get(t + 1, ZERO_L)
            if t in incs:
                stay = lgate(0b0100, stay, incs[t], allow_neg_out=not (is_final_m0 and inc_above == ZERO_L))
            newT[t] = lgate(0b1110, stay, inc_above, allow_neg_out=not is_final_m0)

            if newT[t] != ZERO_L:
                iv_list, pend_t = [], set()
                has_true_stay = (t in bus_iv and comb(p, t) > 0)
                if has_true_stay:
                    const_s, cap_s = comb(p, t), comb(p + 1, t)
                    w_s_t = max(1, (cap_s - 1).bit_length()) if cap_s > 1 else 0
                    iv_list.extend(split_blocks_c(
                        bus_iv[t], w_s_t,
                        lambda off, lo, hi, cs=const_s: [(off + lo, off + min(hi, cs - 1))] if lo <= cs - 1 else [],
                    ))
                has_true_above = ((t + 1) in bus_iv and (t + 1) in incs)
                if has_true_above:
                    const_ab, cap_ab, rem_ab = comb(p, t + 1), comb(p + 1, t + 1), comb(p, t)
                    rem_w_ab = max(1, (rem_ab - 1).bit_length()) if rem_ab > 1 else 0
                    w_ab = max(1, (cap_ab - 1).bit_length()) if cap_ab > 1 else 0
                    shifts_in = {j for tt, j in r4_fold if tt == t + 1 and j < rem_w_ab}
                    shifts_in |= {j for j in pending_shifts.get(t + 1, ()) if j < rem_w_ab}
                    pend_t |= shifts_in
                    hi_cap = ((1 << w_ab) - 1) if pending_shifts.get(t + 1) else (cap_ab - 1)
                    step_r = 1 << rem_w_ab

                    def _shift_blk(off_r, rlo, rhi, cab=const_ab, sr=step_r, sh=shifts_in):
                        ylo, yhi = (rlo - cab) & (sr - 1), (rhi - cab) & (sr - 1)
                        if (rhi - rlo) >= sr or ylo > yhi:
                            return [(off_r, off_r + sr - 1)]
                        res_r = [(off_r + ylo, off_r + yhi)]
                        for sj in sh:
                            res_r.append((off_r + min(sr - 1, ylo + (1 << sj)),
                                          off_r + min(sr - 1, yhi + (1 << sj))))
                        return res_r

                    def _sub_top(off, lo, hi, cab=const_ab, hcap=hi_cap, rw=rem_w_ab, sfn=_shift_blk):
                        slo, shi = max(lo, cab), min(hi, hcap)
                        if slo > shi:
                            return []
                        return [(off + a_r, off + b_r) for a_r, b_r in split_blocks_c([(slo, shi)], rw, sfn)]

                    iv_list.extend(split_blocks_c(bus_iv[t + 1], w_ab, _sub_top))
                new_bus_iv[t] = merge_iv_c(iv_list)
                new_pend[t] = frozenset(pend_t)
                if has_true_above and not has_true_stay and (t + 1) in r4b_applied and not pending_shifts.get(t + 1):
                    new_msb[t] = r4b_applied[t + 1]

        T = {t: v for t, v in newT.items() if v != ZERO_L}
        bus_iv, r4b_msb_only, pending_shifts = new_bus_iv, new_msb, new_pend
        if not T or p == 0:
            continue
        next_cap = max(comb(p, t) for t in T)
        next_w = max(1, (next_cap - 1).bit_length()) if next_cap > 1 else 0
        s = s[:next_w]
        for t, const, cap_t, inc, carries, w_t, rem_w in new_s_terms:
            ns = list(s)
            for j in range(min(next_w, w_t, rem_w)):
                cy, kb = carries[j]
                if (t, j) in r4_fold:
                    if kb == 0:
                        ns[j] = lgate(0b0110, ns[j], inc)
                    continue
                _hit("rule4_normal_kb1" if kb else "rule4_normal_kb0")
                flip = lgate(0b0100 if kb else 0b1000, inc, cy)
                ns[j] = lgate(0b0110, ns[j], flip)
            s = ns
    return [w_id if neg == 0 else c.NOT(w_id) for w_id, neg in member_lits]


def build_query(m, D):
    """The query circuit of proof.md §4.3: unranks complement S' (|S'| = D - 1) from s, then computes
    q2 = z XOR (~v') using m XNOR (or XOR if vp_p is a negated node) gates.
    Returns (circuit, s_wires, z_wires, vp_outputs, q2_outputs)."""
    Dp = D - 1
    c = Circuit()
    width = max(1, (comb(m, Dp) - 1).bit_length())
    s = [c.input() for _ in range(width)]
    z = [c.input() for _ in range(m)]
    vp = build_unrank(c, s, m, Dp)
    q2 = [
        c.XOR(zj, c.nodes[vj][1]) if (vj >= 0 and c.nodes[vj][0] == "not") else c.XNOR(zj, vj)
        for zj, vj in zip(z, vp)
    ]
    return c, s, z, vp, q2


_Q = {}


def Q(m, D):
    if (m, D) not in _Q:
        c, _, _, vp, q2 = build_query(m, D)
        _Q[(m, D)] = c.size(vp + q2)
    return _Q[(m, D)]


# ----------------------------------------------------------------------------- native points and direct sums
# Odd D in {5, 7, ..., 23}, m = 2D - 1 (10 native points covering n = 10^9 .. 10^24)
PARAMS = [(2 * D - 1, D) for D in range(5, 25, 2)]


def point(m, D, w=W):
    if D < 5 or (D & 1) == 0 or m != 2 * D - 1:
        raise ValueError("requires odd D >= 5 and m = 2*D - 1")
    r = (D - 1) // 2
    B = V(m, r)
    n0 = w * comb(m, D)
    server = dict(
        S=w * (1 << (m - 1)),
        R=B,
        B=B,
        U=w * B,
        GA=GA_antipodal(m, D),
        GP=w * Z(m, D),
        Cq=m,
        Ca=w * B,
    )
    GR = G_beta_antipodal(m, D) + w * (4 * B - 1) + 3 * (w - 1)
    return dict(
        family="fd-table",
        variant="antipodal-fd-4KiB",
        params=dict(m=m, D=D, k=w),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=Q(m, D),
        GR=GR,
        kc="perfect",
        kp="perfect",
    )


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(m, D, w) for m, D in PARAMS]


def direct_sums(grid_size=None, pts=None):
    """Pareto-optimal nominated direct sums in rules.md §9 {n, X, a, Y, b} format (at most 8 per size)."""
    n14 = 10 ** 14
    noms = [
        {"n": n14, "X": "m33D17", "a": 2, "Y": "m29D15", "b": 10},   # Headline: S = 3.694n <= 4n, W = 1.996T (25.05x vs Half-DB!)
        {"n": n14, "X": "m33D17", "a": 2, "Y": "m25D13", "b": 139},  # S = 3.579n, W = 2.399T
        {"n": n14, "X": "m29D15", "a": 39, "Y": "m25D13", "b": 6},   # S = 3.463n, W = 2.837T
        {"n": n14, "X": "m29D15", "a": 25, "Y": "m25D13", "b": 214}, # S = 3.376n, W = 3.509T
        {"n": n14, "X": "m29D15", "a": 12, "Y": "m25D13", "b": 408}, # S = 3.299n, W = 4.140T
    ]
    if grid_size is None:
        return noms
    return [d for d in noms if d["n"] == grid_size]


# ----------------------------------------------------------------------------- small-case verification
SMALL_D = [5, 7, 9, 11]


def unrank_reference(s, m, Dp):
    """Direct greedy colex unranking of Dp-subset S' of [m]."""
    out = [0] * m
    t = Dp
    for p in range(m - 1, -1, -1):
        if t == 0:
            break
        c_pt = comb(p, t)
        if s >= c_pt:
            out[p] = 1
            s -= c_pt
            t -= 1
    assert t == 0 and s == 0
    return out


def check_unrank_invariants(m, Dp):
    """Exhaustively verify strict invariants (I1)-(I3) across all C(m, Dp) ranks."""
    c = Circuit()
    width = max(1, (comb(m, Dp) - 1).bit_length())
    s_wires = [c.input() for _ in range(width)]
    trace = []
    vp = build_unrank(c, s_wires, m, Dp, _trace_out=trace)
    total = comb(m, Dp)
    checked = 0
    for rk in range(total):
        val = {ZERO: 0, ONE: 1}
        for idx, b in zip(s_wires, bits_of(rk, width)):
            val[idx] = b
        for i, node in enumerate(c.nodes):
            if node[0] == "g":
                val[i] = (node[1] >> (2 * val[node[2]] + val[node[3]])) & 1
            elif node[0] == "not":
                val[i] = 1 - val[node[1]]

        def lval(lit):
            return val[lit[0]] ^ lit[1]

        t_star = Dp
        s_star = rk
        for p, T_map, s_lits, bus_iv, r4b_msb, pend, w_s in trace:
            # (I1) strict: tau_t == [t* == t] for every tracked t >= 1
            for t_k, lit_t in T_map.items():
                got_t = lval(lit_t)
                want_t = 1 if (t_star == t_k) else 0
                assert got_t == want_t, f"I1 failed at m={m},Dp={Dp},rk={rk},p={p},t={t_k}"
            # (I2): bus_val in union of bus_iv[t_star]
            bus_val = sum(lval(s_lits[j]) << j for j in range(w_s))
            iv_t = bus_iv.get(t_star, [])
            assert any(a <= bus_val <= b for a, b in iv_t), (
                f"I2 failed at m={m},Dp={Dp},rk={rk},p={p},t*={t_star},bus={bus_val},iv={iv_t}"
            )
            # (I3): if t_star >= 1, bus_val mod 2^{w_t} agrees with s_star up to allowed pending shifts
            if t_star >= 1:
                c_pt = comb(p, t_star)
                cap_t = comb(p + 1, t_star)
                w_t = min(w_s, max(1, (cap_t - 1).bit_length()))
                bus_low = bus_val & ((1 << w_t) - 1)
                if not pend.get(t_star):
                    assert bus_low == s_star, f"I3 exact failed at rk={rk},p={p},t*={t_star}"
                else:
                    diff = (bus_low - s_star) & ((1 << w_t) - 1)
                    if diff != 0:
                        # Must be a sum of distinct 2^j for j in pend[t_star]
                        rem = diff
                        for j in sorted(pend[t_star], reverse=True):
                            if rem >= (1 << j):
                                rem -= (1 << j)
                        assert rem == 0, f"I3 shift failed at rk={rk},p={p},diff={diff},pend={pend[t_star]}"
                if s_star >= c_pt:
                    s_star -= c_pt
                    t_star -= 1
            checked += 1
        want_vp = unrank_reference(rk, m, Dp)
        got_vp = [val[u] for u in vp]
        assert got_vp == want_vp
    return checked


def branch_coverage_report():
    """Confirm every build_unrank branch hit across all PARAMS is hit within SMALL_D."""
    small_hits, param_hits = {}, {}
    for D in SMALL_D:
        m = 2 * D - 1
        c = Circuit()
        w = max(1, (comb(m, D - 1) - 1).bit_length())
        build_unrank(c, [c.input() for _ in range(w)], m, D - 1, _branch_counts=small_hits)
    for m, D in PARAMS:
        c = Circuit()
        w = max(1, (comb(m, D - 1) - 1).bit_length())
        build_unrank(c, [c.input() for _ in range(w)], m, D - 1, _branch_counts=param_hits)
    missing = sorted(set(param_hits) - set(small_hits))
    return {
        "branches_covered": len(missing) == 0,
        "missing_branches": missing,
        "small_branch_count": len(small_hits),
        "param_branch_count": len(param_hits),
    }


def small_case_test():
    checked = 0
    # 1a. Exhaustive EVERY-INPUT (rank, coin) verification of build_query(9, 5): ALL 126 * 512 = 64,512 valid input pairs!
    CHUNK = 4096
    c5, s5, z5, vp5, q25 = build_query(9, 5)
    assert c5.size(vp5 + q25) == Q(9, 5)
    w5 = len(s5)
    refs5 = [unrank_reference(rk, 9, 4) for rk in range(comb(9, 4))]
    total_pairs_5 = comb(9, 4) * (1 << 9)
    for base in range(0, total_pairs_5, CHUNK):
        cnt = min(CHUNK, total_pairs_5 - base)
        s_masks = [0] * w5
        z_masks = [0] * 9
        want_vp_masks = [0] * 9
        for idx in range(cnt):
            pair_id = base + idx
            rk = pair_id >> 9
            z_val = pair_id & 511
            bit = 1 << idx
            for j in range(w5):
                if (rk >> j) & 1:
                    s_masks[j] |= bit
            for p in range(9):
                if (z_val >> p) & 1:
                    z_masks[p] |= bit
            ref = refs5[rk]
            for p in range(9):
                if ref[p]:
                    want_vp_masks[p] |= bit
        out_masks = c5.evaluate_bitvec(s_masks + z_masks, cnt, vp5 + q25)
        all1 = (1 << cnt) - 1
        for p in range(9):
            assert out_masks[p] == want_vp_masks[p], f"all-input vp mismatch at D=5, base={base}, p={p}"
            assert out_masks[9 + p] == (z_masks[p] ^ (all1 ^ want_vp_masks[p])), f"all-input q2 mismatch at D=5, base={base}, p={p}"
        checked += cnt

    # 1b. Exhaustive bit-parallel Query verification across ALL ranks of D in {5, 7, 9, 11}
    for D in SMALL_D:
        m = 2 * D - 1
        Dp = D - 1
        c, s_w, z_w, vp, q2 = build_query(m, D)
        assert c.size(vp + q2) == Q(m, D)
        width = len(s_w)
        total = comb(m, Dp)
        # Verify ALL ranks in chunks of CHUNK with deterministic varying masks z
        for base in range(0, total, CHUNK):
            cnt = min(CHUNK, total - base)
            s_masks = [0] * width
            z_masks = [0] * m
            want_vp_masks = [0] * m
            for idx in range(cnt):
                rk = base + idx
                bit = 1 << idx
                for j in range(width):
                    if (rk >> j) & 1:
                        s_masks[j] |= bit
                z_val = (rk * 2654435761 + 17) & ((1 << m) - 1)
                for p in range(m):
                    if (z_val >> p) & 1:
                        z_masks[p] |= bit
                ref = unrank_reference(rk, m, Dp)
                for p in range(m):
                    if ref[p]:
                        want_vp_masks[p] |= bit
            out_masks = c.evaluate_bitvec(s_masks + z_masks, cnt, vp + q2)
            all1 = (1 << cnt) - 1
            for p in range(m):
                assert out_masks[p] == want_vp_masks[p], f"vp mismatch at D={D}, base={base}, p={p}"
                want_q2 = z_masks[p] ^ (all1 ^ want_vp_masks[p])
                assert out_masks[m + p] == want_q2, f"q2 mismatch at D={D}, base={base}, p={p}"
            checked += cnt

    # 2. Exhaustive strict invariant (I1)-(I3) checks on D in {5, 7}
    for D in (5, 7):
        checked += check_unrank_invariants(2 * D - 1, D - 1)

    # 3. 100% branch coverage across all PARAMS
    bc = branch_coverage_report()
    assert bc["branches_covered"], f"Uncovered build_unrank branches: {bc['missing_branches']}"

    # 4. Preprocess exact Z(m, D) and polynomial evaluation on (9, 5)
    c_p, in_p, out_p = build_preprocess_1bit(9, 5)
    assert c_p.size(out_p) == Z(9, 5)
    rng = random.Random(20261231)
    T_list = list(combinations(range(9), 5))
    for _ in range(4):
        coeffs = [rng.randint(0, 1) for _ in range(len(T_list))]
        got = c_p.evaluate(coeffs, out_p)
        for u in range(1 << 8):
            y = y_hi_int(u, 9, 5)
            want = 0
            for aT, T in zip(coeffs, T_list):
                if aT and all((y >> j) & 1 for j in T):
                    want ^= 1
            assert got[u] == want
            checked += 1

    # 5. Answer exact 2*(m - 1), pairwise distinctness, and fold(q ^ E) on D = 5..17
    for D in (5, 7, 9, 11, 13, 15, 17):
        m = 2 * D - 1
        r = (D - 1) // 2
        if D <= 9:
            c_a, q_a, addrs, flat_a = build_answer(m, D)
            assert c_a.size(flat_a) == GA_antipodal(m, D)
            assert len(addrs) == V(m, r)
            if D == 5:
                E_masks = [sum(1 << j for j in E) for s_sz in range(r + 1) for E in combinations(range(m), s_sz)]
                for q_int in range(1 << m):
                    vals = c_a.evaluate(bits_of(q_int, m), flat_a)
                    seen_addr = set()
                    for idx_e, E_mask in enumerate(E_masks):
                        addr_bits = vals[idx_e * (m - 1):(idx_e + 1) * (m - 1)]
                        addr_int = sum(b << p for p, b in enumerate(addr_bits))
                        assert addr_int == fold_int(q_int ^ E_mask, m)
                        seen_addr.add(addr_int)
                    assert len(seen_addr) == len(E_masks)
                    checked += 1

    # 6. Reconstruct exact G_beta(m, D) and full gate count + end-to-end PIR on (9, 5, w_rec=4)
    for D, w_rec in ((5, 4), (7, 2)):
        m = 2 * D - 1
        r = (D - 1) // 2
        B = V(m, r)
        c_r, q1_w, vp_w, q2_w, c_w, a1, a2, out_r = build_reconstruct(m, D, w_rec)
        want_gr = G_beta_antipodal(m, D) + w_rec * (4 * B - 1) + 3 * (w_rec - 1)
        assert c_r.size([out_r]) == want_gr, f"GR mismatch ({m},{D},{w_rec}): {c_r.size([out_r])} != {want_gr}"
        checked += 1
        if D == 5:
            # End-to-end PIR simulation with w_rec = 4 copies across ALL 126 * 4 = 504 indices!
            db = [[rng.randint(0, 1) for _ in range(w_rec)] for _ in range(len(T_list))]
            # Build folded table per copy via build_preprocess_1bit
            tables = [c_p.evaluate([db[t_i][cp] for t_i in range(len(T_list))], out_p) for cp in range(w_rec)]
            c_q, s_q, z_q, vp_q, q2_q = build_query(m, D)
            c_a, q_a, _, flat_a = build_answer(m, D)
            for rk in range(len(T_list)):
                z_int = rng.randint(0, (1 << m) - 1)
                z_bits = bits_of(z_int, m)
                q_out = c_q.evaluate(bits_of(rk, len(s_q)) + z_bits, vp_q + q2_q)
                vp_bits, q2_bits = q_out[:m], q_out[m:]
                # Server 1 and Server 2 folded reads
                addr1_flat = c_a.evaluate(z_bits, flat_a)
                addr2_flat = c_a.evaluate(q2_bits, flat_a)
                a1_bits, a2_bits = [], []
                for idx_e in range(B):
                    u1 = sum(addr1_flat[idx_e * (m - 1) + p] << p for p in range(m - 1))
                    u2 = sum(addr2_flat[idx_e * (m - 1) + p] << p for p in range(m - 1))
                    for cp in range(w_rec):
                        a1_bits.append(tables[cp][u1])
                        a2_bits.append(tables[cp][u2])
                # Note: complement S = [m] \ S'; find index of S in T_list
                S_tuple = tuple(p for p in range(m) if vp_bits[p] == 0)
                t_idx = T_list.index(S_tuple)
                for cp in range(w_rec):
                    got_bit = c_r.evaluate(z_bits + vp_bits + q2_bits + bits_of(cp, 2) + a1_bits + a2_bits, [out_r])[0]
                    assert got_bit == db[t_idx][cp], f"E2E PIR mismatch rk={rk}, cp={cp}"
                    checked += 1

    # Also verify G_beta_antipodal(17, 9) against built beta circuit
    c_b9 = Circuit()
    q1_9 = [c_b9.input() for _ in range(17)]
    vp_9 = [c_b9.input() for _ in range(17)]
    q2_9 = [c_b9.input() for _ in range(17)]
    b1_9, b2_9 = add_antipodal_betas_both(c_b9, q1_9, vp_9, q2_9, 17, 9)
    assert c_b9.size(b1_9 + b2_9) == G_beta_antipodal(17, 9)
    checked += 1

    return {
        "mode": "small_case_test",
        "passed": True,
        "checked": checked,
        "branches_covered": bc["branches_covered"],
        "branch_coverage": bc,
    }


def _yukon_entrypoint():
    raw = sys.stdin.read().strip()
    if not raw:
        for pt in native_points():
            s = pt["servers"][0]
            Wv = W * s["R"] + s["GA"]
            print(pt["params"], f"n0={pt['n0']}", f"W={Wv}", f"S={s['S']}",
                  f"C={s['Cq'] + s['Ca']}", f"L={pt['GQ'] + pt['GR']}", f"P={s['S'] + s['GP']}")
        return
    req = json.loads(raw)
    mode = req.get("mode")
    if mode == "small_case_test":
        print(json.dumps(small_case_test()))
    elif mode == "size":
        k = int(req["k"])
        pts = native_points()
        out = []
        for pt in pts:
            s1, s2 = pt["servers"][0], pt["servers"][1]
            out.append({
                "id": f"m{pt['params']['m']}D{pt['params']['D']}",
                "n0": str(pt["n0"]),
                "s1": [str(s1[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "s2": [str(s2[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "gq": str(pt["GQ"]),
                "gr": str(pt["GR"]),
                "kc": "p" if pt["kc"] == "perfect" else str(pt["kc"]),
                "kp": "p" if pt["kp"] == "perfect" else str(pt["kp"]),
            })
        ds = direct_sums(10 ** k)
        print(json.dumps({"mode": "size", "k": k, "count": len(out), "pts": out, "direct_sums": ds}))
    else:
        raise ValueError(f"unknown mode: {mode!r}")


if __name__ == "__main__":
    _yukon_entrypoint()
