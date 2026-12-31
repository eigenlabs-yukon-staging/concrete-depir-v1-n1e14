"""Cost script: Zero-Omission Colex Euler Coordinate-Drop (ZO-Colex-DROP-p0) + Block-Parallel Antipodal DROP-p0 Hybrid PIR at 4 KiB (rules.md rev 6.4).

Standard library only, exact integers, deterministic. Establishes three self-contained theorems at w = 32768 (4 KiB):
  - Theorem A (zo-colex-drop-p0-4KiB): odd D = 2*r + 1 >= 5, integer m with D + r <= m <= 2*D (k = m - D, r <= k <= D).
      * Stores ONLY the V(m, k) nonzero evaluations {f(y) : |y| >= D} in truncated colex rank order, bijective on
        {|~y| <= k} and strictly in-bounds [0, V(m, k)) on ALL 2^m inputs.
      * Exact worst-case distinct blocks B_j = R_j = V(m - 1, r) <= V(m, k) and U_j = w * V(m - 1, r) <= S_j
        (attained simultaneously at q = 1^m since m - r >= D).
      * Exact polynomial-time Answer gate count GA_zo(m, D) = Phase1 + Phase2 + V(m - 1, r) * G_adder(m, k)
        with ZERO cross-leaf Phase-3 sharing and 0 ODC gates.
      * Exact Preprocess G_P = w * D * V(m, k - 1), Query G_Q = U(m, k) + m, Reconstruct G_R = G_beta_zo(m, D) + w*(4*B - 1) + 3*(w - 1).
  - Theorem B (antipodal-drop-p0-4KiB): odd D = 2*r + 1 >= 5, m = 2*D - 1, integer s >= 0 (b = 2^s blocks per evaluation, w_b = b * w).
      * Antipodal folding stores b * 2^{m - 1} aligned 4 KiB blocks in b disjoint banks of 2^{m - 1} blocks, sharing
        ONE single (54 if r == 2 else 32*r - 5)-gate address generator across all b banks (zero duplicated query-only circuits!).
      * Exact S = b*w*2^{m-1}, R = B = b*V(m-1, r), U = Ca = b*w*V(m-1, r), GA = 54 if r==2 else 32*r - 5,
        GP = b*w*D*V(m, D - 2), Cq = m, GQ = U(m, D - 1) + m, GR = G_beta_zo(m, D) + b*w*(4*V(m-1, r) - 1) + 3*(b*w - 1).
  - Theorem C (zo-ap-mix-4KiB): 1*ZO(m1, D1) + 1*AP(D2, s2) direct sum (zero duplicated query-only subcircuits).

At n = 10^14 within S <= 4n, the headline nominated direct sum 1*ZO34D17 + 1*ZO32D17_AP29D15b2 achieves a new world record:
    W = 1,211,574,692,604 (1.212T, -21.16% below ca39858 1.537T, 41.27x below Half-DB!),
    S = 397,821,610,131,456 (3.9782n <= 4.0n),
    C = 1,126,414,123,103 (-26.70% below ca39858),
    L = 4,508,099,469,031 (-26.70% below ca39858),
    P = 5,434,272,664,846,336.
"""
from itertools import combinations
from math import comb
import json
import random
import sys

W = 32768
P_W = 15
ZERO, ONE = -1, -2
ZERO_L, ONE_L = (ZERO, 0), (ZERO, 1)


def V(m, r):
    return sum(comb(m, s) for s in range(min(m, r) + 1)) if r >= 0 else 0


def P_anti(L, r):
    """Unordered antipodal pairs {z, ~z} of length L with wt(z) <= r and wt(~z) <= r."""
    if L > 2 * r:
        return 0
    cnt = sum(comb(L, w) for w in range(max(0, L - r), min(L, r) + 1))
    assert cnt % 2 == 0
    return cnt // 2


def Z_zo(m, D):
    """Exact 1-bit preprocessing XOR count of Pruned Yates Subset Zeta Transform on {|y| >= D}."""
    return D * V(m, m - D - 1)


# ----------------------------------------------------------------------------- circuit builder, counted exactly
class Circuit:
    def __init__(self):
        self.nodes = []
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
            if table == 0b1100: return a
            if table == 0b0011: return self.NOT(a)
            if table == 0b1010: return b
            return self.NOT(b)
        if table == 0: return ZERO
        if table == 0b1111: return ONE
        key = ("g", table, a, b)
        if key not in self.memo:
            self.nodes.append(key)
            self.memo[key] = len(self.nodes) - 1
        return self.memo[key]

    def AND(self, a, b): return self.gate(0b1000, a, b)
    def OR(self, a, b): return self.gate(0b1110, a, b)
    def NOR(self, a, b): return self.gate(0b0001, a, b)
    def ANDN(self, a, b): return self.gate(0b0100, a, b)
    def NAND(self, a, b): return self.gate(0b0111, a, b)
    def XOR(self, a, b): return self.gate(0b0110, a, b)
    def XNOR(self, a, b): return self.gate(0b1001, a, b)
    def MUX(self, s, a, b): return self.XOR(a, self.AND(s, self.XOR(a, b)))

    def size(self, outputs):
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
                va, vb = val[a], val[b]
                out = 0
                if t & 1: out |= (all1 ^ va) & (all1 ^ vb)
                if t & 2: out |= (all1 ^ va) & vb
                if t & 4: out |= va & (all1 ^ vb)
                if t & 8: out |= va & vb
                val[i] = out
        return [0 if o == ZERO else (all1 if o == ONE else val[o]) for o in outputs]


def bits_of(value, width):
    return [(value >> p) & 1 for p in range(width)]


def from_bits(bits):
    return sum(b << p for p, b in enumerate(bits))


def index_width(n):
    return max(1, (n - 1).bit_length())


# ----------------------------------------------------------------------------- canonical reference circuits (D, E, M)
def add_constant(c, x, const, width):
    carry, out = ZERO, []
    for p in range(width):
        k = (const >> p) & 1
        xp = x[p] if p < len(x) else ZERO
        if k == 0:
            out.append(c.XOR(xp, carry)); carry = c.AND(xp, carry)
        else:
            out.append(c.XNOR(xp, carry)); carry = c.OR(xp, carry)
    return out, carry


def ref_E(n, m):
    c = Circuit()
    l = index_width(n)
    x = [c.input() for _ in range(l)]
    out, ge = add_constant(c, x, (1 << l) - (m % (1 << l)), l)
    if m >= (1 << l):
        ge = ZERO
    elif m == 0:
        ge = ONE
    return c.size(out + [ge])


def build_mux_tree(c, strings, t):
    items = list(strings)
    level = 0
    while len(items) > 1:
        nxt = []
        for a in range(0, len(items) - 1, 2):
            nxt.append([c.MUX(t[level], u, v) for u, v in zip(items[a], items[a + 1])])
        if len(items) % 2:
            nxt.append(items[-1])
        items, level = nxt, level + 1
    return items[0]


# ----------------------------------------------------------------------------- signed-literal gate helper
def _make_lgate(c):
    def lgate(table, a, b_l, allow_neg_out=True):
        wa, na = a
        wb, nb_ = b_l
        if na:
            table = sum(((table >> (2 * (1 - u) + v_)) & 1) << (2 * u + v_) for u in (0, 1) for v_ in (0, 1))
        if nb_:
            table = sum(((table >> (2 * u + (1 - v_))) & 1) << (2 * u + v_) for u in (0, 1) for v_ in (0, 1))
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
        if wa >= 0 and wb >= 0 and c.nodes[wa][0] == "g" and c.nodes[wb][0] == "g":
            _, ta, pa, qa = c.nodes[wa]
            _, tb, pb, qb = c.nodes[wb]
            if (pa, qa) == (pb, qb):
                comb_t = 0
                for x in (0, 1):
                    for y in (0, 1):
                        va = (ta >> (2 * x + y)) & 1
                        vb = (tb >> (2 * x + y)) & 1
                        comb_t |= ((table >> (2 * va + vb)) & 1) << (2 * x + y)
                return lgate(comb_t, (pa, 0), (qa, 0), allow_neg_out=allow_neg_out)
        if wa > wb:
            wa, wb = wb, wa
            table = sum(((table >> (2 * v_ + u)) & 1) << (2 * u + v_) for u in (0, 1) for v_ in (0, 1))
        if table == 0: return ZERO_L
        if table == 15: return ONE_L
        if table == 0b1100: return (wa, 0)
        if table == 0b0011: return (wa, 1)
        if table == 0b1010: return (wb, 0)
        if table == 0b0101: return (wb, 1)
        if allow_neg_out and (table & 1):
            return (c.gate(table ^ 15, wa, wb), 1)
        return (c.gate(table, wa, wb), 0)
    return lgate


# ----------------------------------------------------------------------------- coin-free complement unranking (§4.3)
IV_CAP = 8
BLOCK_CAP = 4


def _max_masked_on_interval(a, b, clear_mask):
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
    assert m - Dp >= 5 and Dp >= 1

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
        wa, na = a; wb, nb = b
        if na: table = sum(((table >> (2 * (1 - x) + y)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if nb: table = sum(((table >> (2 * x + (1 - y))) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if wa == ZERO and wb == ZERO: return ONE_L if (table & 1) else ZERO_L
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
        if table == 0: return ZERO_L
        if table == 15: return ONE_L
        if table == 0b1100: return (wa, 0)
        if table == 0b0011: return (wa, 1)
        if table == 0b1010: return (wb, 0)
        if table == 0b0101: return (wb, 1)
        if allow_neg_out and (table & 1): return (c.gate(table ^ 15, wa, wb), 1)
        return (c.gate(table, wa, wb), 0)

    T = {Dp: ONE_L}
    bus_iv = {Dp: [(0, comb(m, Dp) - 1)]}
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
                               dict(pending_shifts), w_s))
        incs, new_s_terms = {}, []
        for t, Tt in T.items():
            if Tt == ZERO_L: continue
            const = comb(p, t)
            if const == 0:
                _hit("const_zero")
                incs[t] = Tt
                continue
            cap_t = comb(p + 1, t)
            if const >= cap_t: continue
            w_t = min(len(s), max(1, (cap_t - 1).bit_length()))
            rem_cap = comb(p, t - 1)
            rem_w = max(1, (rem_cap - 1).bit_length()) if rem_cap > 1 else 0
            neg = (1 << (w_t + 1)) - const
            has_pend_t = bool(pending_shifts.get(t))
            carry, carries, skipped_mask = ZERO_L, [], 0
            for j in range(w_t):
                kb = (neg >> j) & 1
                carries.append((carry, kb))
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
                if t2 == t: continue
                iv2 = mod_iv_c(iv_raw, mod_wt)
                if max((_max_masked_on_interval(a, b_v, skipped_mask) for a, b_v in iv2), default=-1) < const: continue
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
            if t == 1: _hit("rule1_skip_t1")
            else:
                _hit("rule2_trim_rem_w")
                new_s_terms.append((t, const, cap_t, inc, carries, w_t, rem_w))
        if not incs: continue
        inc_list = list(incs.values())
        inc_any = ZERO_L
        for idx_i, inc in enumerate(inc_list):
            inc_any = lgate(0b1110, inc_any, inc, allow_neg_out=(idx_i < len(inc_list) - 1))
        member_lits[p] = inc_any

        r4_fold = set()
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

        newT, new_bus_iv, new_pend = {}, {}, {}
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

        T = {t: v for t, v in newT.items() if v != ZERO_L}
        bus_iv, pending_shifts = new_bus_iv, new_pend
        if not T or p == 0: continue
        next_cap = max(comb(p, t) for t in T)
        next_w = max(1, (next_cap - 1).bit_length()) if next_cap > 1 else 0
        s = s[:next_w]
        for t, const, cap_t, inc, carries, w_t, rem_w in new_s_terms:
            ns = list(s)
            for j in range(min(next_w, w_t, rem_w)):
                cy, kb = carries[j]
                if (t, j) in r4_fold:
                    if kb == 0: ns[j] = lgate(0b0110, ns[j], inc)
                    continue
                _hit("rule4_normal_kb1" if kb else "rule4_normal_kb0")
                flip = lgate(0b0100 if kb else 0b1000, inc, cy)
                ns[j] = lgate(0b0110, ns[j], flip)
            s = ns
    return member_lits


def build_unrank_circuit(m, Dp):
    c = Circuit()
    width = max(1, (comb(m, Dp) - 1).bit_length())
    s = [c.input() for _ in range(width)]
    vp_lits = build_unrank(c, s, m, Dp)
    return c, s, vp_lits


_U = {}


def U(m, Dp):
    if (m, Dp) not in _U:
        c, _, vp_lits = build_unrank_circuit(m, Dp)
        _U[(m, Dp)] = c.size([w for w, _ in vp_lits])
    return _U[(m, Dp)]


def unrank_reference(s, m, Dp):
    out = [0] * m
    t = Dp
    for p in range(m - 1, -1, -1):
        if t == 0: break
        c_pt = comb(p, t)
        if s >= c_pt:
            out[p] = 1; s -= c_pt; t -= 1
    assert t == 0 and s == 0
    return out


# ----------------------------------------------------------------------------- Theorem A: ZO-Colex-DROP-p0 circuits
def rank_colex_reference(v_int, m, k):
    s, ans = 0, 0
    for p in range(m):
        if (v_int >> p) & 1:
            if s < k:
                ans += comb(p, s + 1)
                s += 1
    if s > 0:
        ans += V(m, s - 1)
    return ans


def drop_p0_shift_y(q_int, E_mask, m, D):
    r = (D - 1) // 2
    p0_cap = m - r - 1
    p0 = p0_cap
    for p in range(p0_cap):
        if (q_int >> p) & 1:
            p0 = p
            break
    y = q_int
    for e in range(m - 1):
        if (E_mask >> e) & 1:
            y ^= 1 << (e if e < p0 else e + 1)
    return y


def build_zo_preprocess_1bit(m, D):
    k = m - D
    full_mask = (1 << m) - 1
    c = Circuit()
    table = {}
    in_wires = []
    for y in range(1 << m):
        wc = y.bit_count()
        if wc == D:
            w = c.input()
            table[y] = w
            in_wires.append((y, w))
        elif wc > D:
            table[y] = ZERO
    for i in range(m):
        bit = 1 << i
        for y in range(1 << m):
            if (y & bit) and y.bit_count() > D:
                a, b = table[y], table[y ^ bit]
                if a == ZERO:
                    table[y] = b
                elif b != ZERO:
                    table[y] = c.XOR(a, b)
    outs = [None] * V(m, k)
    for y in range(1 << m):
        if y.bit_count() >= D:
            outs[rank_colex_reference(y ^ full_mask, m, k)] = table[y]
    return c, in_wires, outs


def _colex_bit_bounds(m, k, j, bit):
    mod = 1 << (bit + 1)
    half = 1 << bit
    can_both_1 = False
    u1_imp_u2 = True
    u2_imp_u1 = True
    can_cout = False
    cin_imp = True
    cin_disj = True
    for sp in range(0, j + 1):
        base = V(m, sp - 1) if sp > 0 else 0
        lo_u1, hi_u1 = base, base + comb(m, sp) - 1
        if ((lo_u1 & half) != 0) or ((hi_u1 >> bit) > (lo_u1 >> bit)):
            u1_imp_u2 = False
    for sp in range(j + 1, k + 1):
        base = V(m, sp - 1)
        for pj in range(j, m - (sp - j) + 1):
            aj = comb(pj, j + 1)
            aj_bit = (aj >> bit) & 1
            lo_c, hi_c = base, base + comb(pj, j) - 1
            can_u1_1 = ((lo_c & half) != 0) or ((hi_c >> bit) > (lo_c >> bit))
            can_u1_0 = ((lo_c & half) == 0) or ((hi_c >> bit) > (lo_c >> bit))
            if can_u1_1 and aj_bit == 1: can_both_1 = True
            if can_u1_1 and aj_bit == 0: u1_imp_u2 = False
            if can_u1_0 and aj_bit == 1: u2_imp_u1 = False
            max_c_mod = (mod - 1) if ((hi_c >> (bit + 1)) > (lo_c >> (bit + 1))) else (hi_c & (mod - 1))
            if (aj & (mod - 1)) + max_c_mod >= mod: can_cout = True
            if bit > 0:
                aj_low = aj & (half - 1)
                if aj_low > 0:
                    thresh = half - aj_low
                    b_lo, b_hi = lo_c >> bit, hi_c >> bit
                    h0 = h1 = False
                    r_hi = (hi_c & (half - 1)) if b_lo == b_hi else (half - 1)
                    if r_hi >= thresh:
                        if b_lo & 1: h1 = True
                        else: h0 = True
                    if b_hi > b_lo and (hi_c & (half - 1)) >= thresh:
                        if b_hi & 1: h1 = True
                        else: h0 = True
                    if b_hi - b_lo >= 2:
                        if b_hi - b_lo >= 3: h0 = h1 = True
                        elif (b_lo + 1) & 1: h1 = True
                        else: h0 = True
                    if h0:
                        if aj_bit == 0: cin_imp = False
                        else: cin_disj = False
                    if h1:
                        if aj_bit == 1: cin_imp = False
                        else: cin_disj = False
    return can_both_1, u1_imp_u2, u2_imp_u1, can_cout, cin_imp, cin_disj


def _make_raw_lgate(c):
    """Non-memoizing, non-folding signed-literal gate emitter for Phase 3.
    Only propagates static constants ZERO_L/ONE_L; never consults global c.memo and never folds wa==wb or same-parent pairs."""
    def rlgate(table, a, b_l):
        wa, na = a
        wb, nb_ = b_l
        if na:
            table = sum(((table >> (2 * (1 - u) + v_)) & 1) << (2 * u + v_) for u in (0, 1) for v_ in (0, 1))
        if nb_:
            table = sum(((table >> (2 * u + (1 - v_))) & 1) << (2 * u + v_) for u in (0, 1) for v_ in (0, 1))
        if wa == ZERO and wb == ZERO:
            return ONE_L if (table & 1) else ZERO_L
        if wa == ZERO:
            g0, g1 = table & 1, (table >> 1) & 1
            return (ONE_L if g0 else ZERO_L) if g0 == g1 else ((wb, 0) if (g0, g1) == (0, 1) else (wb, 1))
        if wb == ZERO:
            g0, g1 = table & 1, (table >> 2) & 1
            return (ONE_L if g0 else ZERO_L) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
        if wa > wb:
            wa, wb = wb, wa
            table = sum(((table >> (2 * v_ + u)) & 1) << (2 * u + v_) for u in (0, 1) for v_ in (0, 1))
        if table == 0: return ZERO_L
        if table == 15: return ONE_L
        if table == 0b1100: return (wa, 0)
        if table == 0b0011: return (wa, 1)
        if table == 0b1010: return (wb, 0)
        if table == 0b0101: return (wb, 1)
        c.nodes.append(("g", table, wa, wb))
        return (len(c.nodes) - 1, 0)
    return rlgate


def _emit_colex_leaf_adder(c, m, k, st_final, A, bounds_cache):
    """Build single-leaf Colex rank adder B_0(s') + A[0] + ... + A[k-1] using leaf-local B0 prefix sharing
    and non-memoizing, non-folding rlgate so every leaf emits identically G_adder_colex(m, k) gates."""
    rlgate = _make_raw_lgate(c)
    vk1 = V(m, k - 1)
    b0_memo = {}

    def b0_xor(a, b_l):
        if a == ZERO_L: return b_l
        if b_l == ZERO_L: return a
        if a == ONE_L: return (b_l[0], b_l[1] ^ 1)
        if b_l == ONE_L: return (a[0], a[1] ^ 1)
        wa, na = a
        wb, nb_ = b_l
        if wa > wb:
            wa, na, wb, nb_ = wb, nb_, wa, na
        key = (wa, wb, na ^ nb_)
        if key not in b0_memo:
            tbl = 0b1001 if (na ^ nb_) else 0b0110
            c.nodes.append(("g", tbl, wa, wb))
            b0_memo[key] = (len(c.nodes) - 1, 0)
        return b0_memo[key]

    B0 = [ONE_L if ((vk1 >> bit) & 1) else ZERO_L for bit in range(vk1.bit_length())]
    for j in range(k):
        diff_val = vk1 ^ (V(m, j - 1) if j > 0 else 0)
        stj = st_final[j]
        for bit in range(vk1.bit_length()):
            if (diff_val >> bit) & 1:
                B0[bit] = b0_xor(B0[bit], stj)
    cur = B0
    for j in range(k):
        mx = min(V(m, k) - 1, vk1 + sum(comb(m - 1, t + 1) for t in range(j + 1)))
        new_w = mx.bit_length()
        out, carry = [], ZERO_L
        for bit in range(new_w):
            u1 = cur[bit] if bit < len(cur) else ZERO_L
            u2 = A[j][bit] if bit < len(A[j]) else ZERO_L
            can_both_1, u1_imp_u2, u2_imp_u1, can_cout, cin_imp, cin_disj = bounds_cache[(j, bit)]
            no_cout = (bit == new_w - 1) or (not can_cout)
            if u1 == ZERO_L and u2 == ZERO_L: s12, c12 = ZERO_L, ZERO_L
            elif u1 == ZERO_L: s12, c12 = u2, ZERO_L
            elif u2 == ZERO_L: s12, c12 = u1, ZERO_L
            else:
                if not can_both_1: s12, c12 = rlgate(0b0110, u1, u2), ZERO_L
                elif u1_imp_u2: s12, c12 = rlgate(0b0100, u2, u1), (ZERO_L if no_cout else u1)
                elif u2_imp_u1: s12, c12 = rlgate(0b0100, u1, u2), (ZERO_L if no_cout else u2)
                else:
                    s12 = rlgate(0b0110, u1, u2)
                    c12 = ZERO_L if no_cout else rlgate(0b1000, u1, u2)
            if carry == ZERO_L: out.append(s12); carry = c12
            elif s12 == ZERO_L: out.append(carry); carry = c12
            else:
                out.append(rlgate(0b0110, s12, carry))
                if no_cout: carry = ZERO_L
                else:
                    c3 = ZERO_L if cin_disj else (carry if cin_imp else rlgate(0b1000, carry, s12))
                    carry = c12 if c3 == ZERO_L else (c3 if c12 == ZERO_L else rlgate(0b0110, c12, c3))
        cur = out
    return [c.NOT(w) if ng else w for w, ng in cur]


def _colex_bounds_table(m, k):
    vk1 = V(m, k - 1)
    bounds_cache = {}
    for j in range(k):
        mx = min(V(m, k) - 1, vk1 + sum(comb(m - 1, t + 1) for t in range(j + 1)))
        for bit in range(mx.bit_length()):
            bounds_cache[(j, bit)] = _colex_bit_bounds(m, k, j, bit)
    return bounds_cache


def G_adder_colex(m, k):
    w_by_j = [comb(m - 1, j + 1).bit_length() for j in range(k)]
    c = Circuit()
    st_s = [(c.input(), 0) for _ in range(k)]
    A_s = [[(c.input(), 0) if any((comb(p, j + 1) >> bit) & 1 for p in range(j + 1, m)) else ZERO_L
            for bit in range(w_by_j[j])] for j in range(k)]
    bounds_cache = _colex_bounds_table(m, k)
    b0 = len(c.nodes)
    addr_w = _emit_colex_leaf_adder(c, m, k, st_s, A_s, bounds_cache)
    sz = c.size(addr_w)
    assert sz == len(c.nodes) - b0
    return sz


def build_zo_answer(m, D):
    k, r = m - D, (D - 1) // 2
    p0_cap = m - r - 1
    assert D >= 5 and D % 2 == 1 and D + r <= m <= 2 * D
    c = Circuit()
    q = [c.input() for _ in range(m)]
    lgate = _make_lgate(c)
    zero_q = [ONE_L]
    first_q = []
    for p in range(p0_cap):
        qp = (q[p], 0)
        first_q.append(None if p == 1 else lgate(0b1000, zero_q[p], qp, allow_neg_out=True))
        zero_q.append(lgate(0b0100, zero_q[p], qp, allow_neg_out=True))

    w_by_j = [comb(m - 1, j + 1).bit_length() for j in range(k)]
    nodes = [(0, 0, 0, 0, {}, [[ZERO_L] * w_by_j[j] for j in range(k)])]
    for p in range(m):
        nxt = []
        if p < p0_cap:
            for E_mask, e_wt, prev_ep, w_zero, st_pos, A_cur in nodes:
                vp_pos = (q[p], 1) if prev_ep == 0 else (q[p], 0)
                take_pos = {j: lgate(0b1000, sw, vp_pos) for j, sw in st_pos.items()}
                skip_pos = {j: lgate(0b0100, sw, vp_pos) for j, sw in st_pos.items()}
                base_st = {}
                for j in range(k):
                    parts = []
                    if j in skip_pos: parts.append(skip_pos[j])
                    if (j - 1) in take_pos: parts.append(take_pos[j - 1])
                    if j == w_zero:
                        if p == 1:
                            base_st[j] = lgate(0b0110, (q[0], 0), (q[1], 0))
                            continue
                        parts.append(first_q[p])
                    if len(parts) == 1: base_st[j] = parts[0]
                    elif len(parts) == 2: base_st[j] = lgate(0b0110, parts[0], parts[1])
                    elif len(parts) == 3: base_st[j] = lgate(0b0110, lgate(0b0110, parts[0], parts[1]), parts[2])
                has1 = (e_wt < r)
                for ep in ((0, 1) if has1 else (0,)):
                    nE = E_mask | (ep << p)
                    nA = [list(row) for row in A_cur]
                    for j in range(k):
                        val_pos = comb(p, j + 1)
                        if val_pos == 0: continue
                        tk_parts = []
                        if j in take_pos: tk_parts.append(take_pos[j])
                        if ep == 0 and j == w_zero: tk_parts.append(zero_q[p + 1])
                        if not tk_parts: continue
                        tk = tk_parts[0] if len(tk_parts) == 1 else lgate(0b0110, tk_parts[0], tk_parts[1], allow_neg_out=(p == 1))
                        for bit in range(w_by_j[j]):
                            if (val_pos >> bit) & 1:
                                nA[j][bit] = tk if nA[j][bit] == ZERO_L else lgate(0b0110, nA[j][bit], tk, allow_neg_out=False)
                    nxt.append((nE, e_wt + ep, ep, w_zero + (1 - ep), base_st, nA))
        elif p == p0_cap:
            for E_mask, e_wt, prev_ep, w_zero, st_pos, A_cur in nodes:
                vp_pos = (q[p], 1) if prev_ep == 0 else (q[p], 0)
                take_pos = {j: lgate(0b1000, sw, vp_pos) for j, sw in st_pos.items()}
                skip_pos = {j: lgate(0b0100, sw, vp_pos) for j, sw in st_pos.items()}
                nA = [list(row) for row in A_cur]
                for j, tk in take_pos.items():
                    val_pos = comb(p, j + 1)
                    if val_pos == 0: continue
                    for bit in range(w_by_j[j]):
                        if (val_pos >> bit) & 1:
                            nA[j][bit] = tk if nA[j][bit] == ZERO_L else lgate(0b0110, nA[j][bit], tk, allow_neg_out=False)
                new_st = {}
                for j in range(k):
                    parts = []
                    if j in skip_pos: parts.append(skip_pos[j])
                    if (j - 1) in take_pos: parts.append(take_pos[j - 1])
                    if len(parts) == 1: new_st[j] = parts[0]
                    elif len(parts) == 2: new_st[j] = lgate(0b0110, parts[0], parts[1])
                nxt.append((E_mask, e_wt, 0, w_zero, new_st, nA))
        else:
            e = p - 1
            vp0, vp1 = (q[p], 1), (q[p], 0)
            for E_mask, e_wt, _, w_zero, st_pos, A_cur in nodes:
                has1 = (e_wt < r)
                a_map = {j: lgate(0b1000, sw, vp0) for j, sw in st_pos.items()}
                b_map = {j: lgate(0b1000, sw, vp1) for j, sw in st_pos.items()}
                for ep in ((0, 1) if has1 else (0,)):
                    nE = E_mask | (ep << e)
                    take_map = a_map if ep == 0 else b_map
                    skip_map = b_map if ep == 0 else a_map
                    nA = [list(row) for row in A_cur]
                    for j, tk in take_map.items():
                        val_pos = comb(p, j + 1)
                        if val_pos == 0: continue
                        for bit in range(w_by_j[j]):
                            if (val_pos >> bit) & 1:
                                nA[j][bit] = tk if nA[j][bit] == ZERO_L else lgate(0b0110, nA[j][bit], tk, allow_neg_out=False)
                    new_st = {}
                    for j in range(k):
                        parts = []
                        if j in skip_map: parts.append(skip_map[j])
                        if (j - 1) in take_map: parts.append(take_map[j - 1])
                        if len(parts) == 1: new_st[j] = parts[0]
                        elif len(parts) == 2: new_st[j] = lgate(0b0110, parts[0], parts[1])
                    nxt.append((nE, e_wt + ep, 0, w_zero, new_st, nA))
        nodes = nxt

    bounds_cache = _colex_bounds_table(m, k)
    addrs_by_E, flat_outs, per_leaf = {}, [], []
    for E_mask, _, _, _, st_final, A in nodes:
        b0 = len(c.nodes)
        addr_w = _emit_colex_leaf_adder(c, m, k, st_final, A, bounds_cache)
        per_leaf.append(len(c.nodes) - b0)
        addrs_by_E[E_mask] = addr_w
        flat_outs.extend(addr_w)
    return c, q, addrs_by_E, flat_outs, per_leaf


_GA_ZO_CACHE = {}


def GA_zo(m, D):
    key = (m, D)
    if key in _GA_ZO_CACHE:
        return _GA_ZO_CACHE[key]
    k, r = m - D, (D - 1) // 2
    p0_cap = m - r - 1
    assert D >= 5 and D % 2 == 1 and D + r <= m <= 2 * D
    g_zq = 2 * p0_cap - 3
    g_ts = 0
    for p in range(m):
        if p == 0: pass
        elif p == 1: g_ts += 2
        elif p == 2:
            N, P = V(1, r), P_anti(1, r)
            n_st = min(2, k); n_pair = max(0, min(2, k) - max(0, 2 - k))
            g_ts += (N * n_st - P * n_pair) * 2
        elif p == 3:
            N, P = V(2, r), P_anti(2, r)
            g = ((2 * N - 2 * P) if k >= 3 else N) * 2
            if k >= 2: g += (1 if r == 0 else 2) * 2
            g_ts += g
        else:
            d = p - 1; N, P = V(d, r), P_anti(d, r)
            n_st = min(d + 1, k); n_pair = max(0, min(n_st - 1, d) - max(0, d - (n_st - 1)) + 1)
            g_ts += (N * n_st - P * n_pair) * 2
    g_st = 0
    for p in range(m):
        if p == 0: pass
        elif p == 1: g_st += (1 if k >= 2 else 0)
        elif p < p0_cap:
            for w in range(min(p, r) + 1):
                cnt = comb(p, w)
                n_sec = comb(p - 1, w - 1) if (p - w <= r and w >= 1) else 0
                n_fst = cnt - n_sec; w_zero = p - w
                c_all = sum((1 if 1 <= j <= p - 1 else 0) + (1 if j == w_zero else 0) for j in range(min(p + 1, k)))
                c_unp = sum((1 if 1 <= j <= p - 1 else 0) + (1 if j == w_zero else 0) for j in range(min(p + 1, k)) if (p - j) >= k)
                g_st += n_fst * c_all + n_sec * c_unp
        else:
            L = p; N, P = V(L, r), P_anti(L, r)
            n_mid = min(p - 1, k - 1); n_mp = max(0, min(n_mid, L - 1) - max(1, L - n_mid) + 1)
            g_st += N * n_mid - P * n_mp
    g_tk = 0
    for p in range(2, p0_cap):
        raw = sum(comb(p, w) for w in range(max(1, p - k + 1), min(p, r) + 1))
        L = p - 1; lo = max(0, L - (r - 1), L - (k - 1)); hi = min(L, r - 1, k - 1)
        n_pairs = sum(comb(L, wh) for wh in range(lo, hi + 1)) // 2 if lo <= hi else 0
        g_tk += raw - n_pairs
    w_by_j = [comb(m - 1, j + 1).bit_length() for j in range(k)]
    g_A = 0
    for j in range(k):
        seen_prefixes = set(); pref = [0] * w_by_j[j]
        for p in range(j + 1, m):
            val_pos = comb(p, j + 1); new_g = 0
            for bit in range(w_by_j[j]):
                if (val_pos >> bit) & 1:
                    pm = pref[bit]; nm = pm | (1 << p); pref[bit] = nm
                    if pm != 0 and nm not in seen_prefixes:
                        seen_prefixes.add(nm); new_g += 1
            if new_g == 0: continue
            if p < p0_cap:
                n_base = V(p, r); w_need = p - j
                n_extra = comb(p, w_need) if (0 <= w_need < r) else 0
                g_A += new_g * (n_base + n_extra)
            else:
                g_A += new_g * V(p, r)
    g_add = V(m - 1, r) * G_adder_colex(m, k)
    ans = g_zq + g_ts + g_st + g_tk + g_A + g_add
    _GA_ZO_CACHE[key] = ans
    return ans


def build_zo_query(m, D):
    k = m - D
    c = Circuit()
    width = max(1, (comb(m, k) - 1).bit_length())
    s = [c.input() for _ in range(width)]
    z = [c.input() for _ in range(m)]
    vp_lits = build_unrank(c, s, m, k)
    q2 = [c.XOR(zj, w) if neg else c.XNOR(zj, w) for zj, (w, neg) in zip(z, vp_lits)]
    vp_wires = [w for w, _ in vp_lits]
    return c, s, z, vp_lits, vp_wires, q2


def Q_zo(m, D):
    return U(m, m - D) + m


def _add_threshold_popcount_opt(c, bits, lo, hi, last_t1_override):
    m = len(bits)
    i_last_t1 = m - lo + 1
    dp = {}
    for i in range(1, m + 1):
        b = bits[i - 1]
        for t in range(max(1, lo - (m - i)), min(i, hi) + 1):
            if t == 1:
                if i == 1: dp[(1, 1)] = b
                elif i == i_last_t1: dp[(i, 1)] = last_t1_override
                else: dp[(i, 1)] = c.OR(dp[(i - 1, 1)], b)
            elif t == i:
                dp[(i, i)] = c.AND(dp[(i - 1, i - 1)], b)
            else:
                prev_t1 = dp[(i - 1, t - 1)]
                if isinstance(prev_t1, tuple):
                    w_o, neg_o = prev_t1
                    term = c.gate(0b0010, w_o, b) if neg_o else c.AND(w_o, b)
                else:
                    term = c.AND(prev_t1, b)
                dp[(i, t)] = c.OR(dp[(i - 1, t)], term)
    return {t: dp[(m, t)] for t in range(lo, hi + 1)}, dp


def G_beta_drop_p0(m, D):
    r = (D - 1) // 2
    p0_cap = m - r - 1
    vp0_last = m - r - 3
    shared = p0_cap + (m - r + 1) + (2 * m - 2) + r
    per_base = 4 * p0_cap + 3 * vp0_last
    parq_s0 = sum(comb(m - r + s if s < r - 1 else m - 1, s) for s in range(2, r + 1))
    parq_s1_skip = sum(comb((m - r + s if s < r - 1 else m - 1) - p0_cap, s) for s in range(2, r + 1))
    u1_single = p0_cap + (m - 1)
    body_common = (
        4 * (V(m - 1, r) - m)
        + u1_single
        + 2 * (V(m - 1, r - 2) - 1)
        + 4 * comb(m - 1, r - 1)
        + 3 * comb(m - 1, r)
    )
    cse_allS = (1 << r) - 1 - r
    return shared + 2 * (per_base + body_common) + 2 * parq_s0 - parq_s1_skip - cse_allS - (r + 1)


def G_beta_zo_drop_p0(m, D):
    r = (D - 1) // 2
    p0_cap = m - r - 1
    g_drop = G_beta_drop_p0(m, D)
    hi_pop = min(m, D + r)
    g_thresh_1_new = 0
    for i in range(1, m + 1):
        for t in range(max(1, (D - r) - (m - i)), min(i, hi_pop) + 1):
            if t == 1: continue
            elif t == i: g_thresh_1_new += 1
            else: g_thresh_1_new += 2
    g_gecnt_1 = (
        (comb(m - 1, 2) - 1)
        + ((comb(m - 2, 2) - 1) if r >= 3 else 0)
        + sum((comb(m - 1, s) - 1) * (2 * s - 2) for s in range(3, r + 1))
    )
    hi_2 = (m - 1) if r <= 3 else (m - r + 2)
    new_par_s0 = comb(m - 1, 2) - comb(hi_2, 2)
    new_par_s1 = comb(m - 1, 2) - (comb(hi_2, 2) - comb(hi_2 - p0_cap, 2))
    g_comb_base = 1 + (m - 1) * (3 if D + 1 <= m else 2)
    if r >= 2:
        g_comb_base += comb(m - 1, 2) * (5 if D + 2 <= m else 4)
    for s in range(3, r + 1):
        n_terms = sum(1 for k_i in range(s) if D - s + 2 * k_i <= m)
        has_top = 1 if (D + s <= m) else 0
        g_comb_base += comb(m - 1, s) * (2 * n_terms + has_top)
    return g_drop + 2 * g_thresh_1_new + 2 * g_gecnt_1 + 2 * g_comb_base + new_par_s0 + new_par_s1 - 2 * p0_cap


def add_zo_drop_p0_betas_both(c, q1, vp, q2, m, D):
    r = (D - 1) // 2
    p0_cap = m - r - 1
    vp0_last = m - r - 3
    subsets = [E for s in range(r + 1) for E in combinations(range(m - 1), s)]
    dv = [c.XOR(vp[k_i], vp[k_i + 1]) for k_i in range(p0_cap)]
    q1_pref = q1[0]
    q1_pref_mr1 = None
    for p in range(1, m - r + 1):
        q1_pref = c.XOR(q1_pref, q1[p])
        if p == m - r - 1:
            q1_pref_mr1 = q1_pref
    g_par = c.XNOR(vp[0], c.gate(0b1101, q1[1], vp[1]))
    for p in range(2, m):
        g_par = c.XOR(g_par, c.gate(0b1101, q1[p], vp[p]))
    tail_nvq_qq = {k_i: c.AND(vp[k_i + 1], q1[k_i + 1]) for k_i in range(p0_cap, m - 1)}
    E_tail = tuple(range(m - r, m - 1))
    E_full = tuple(range(p0_cap, m - 1))
    s0_padj_tail = {}
    s0_parq_full = None
    q1_par = None
    hi_pop = min(m, D + r)
    outs = []
    for srv, q in enumerate((q1, q2)):
        seen = [q[0]]
        for p in range(1, p0_cap):
            seen.append(c.OR(seen[-1], q[p]))
        vp0 = c.gate(0b0100, q[0], vp[0])
        for p in range(1, vp0_last):
            fp = c.gate(0b0100, q[p], seen[p - 1])
            vp0 = c.OR(vp0, c.gate(0b0100, fp, vp[p]))
        vp0 = c.OR(vp0, c.gate(0b0001, seen[vp0_last - 1], vp[vp0_last]))
        qq = [c.AND(seen[k_i], q[k_i + 1]) if k_i < p0_cap else q[k_i + 1] for k_i in range(m - 1)]
        vq = []
        for k_i in range(m - 1):
            if k_i < p0_cap:
                vq.append((c.XNOR(vp[k_i], c.AND(seen[k_i], dv[k_i])), 0))
            else:
                vq.append((vp[k_i + 1], 1))
        g_bit = c.gate(0b1011, vp0, g_par)

        def lit_and(a, b):
            wa, na = a; wb, nb = b
            if na == 0 and nb == 0: return c.AND(wa, wb)
            if na == 0 and nb == 1: return c.gate(0b0100, wa, wb)
            if na == 1 and nb == 0: return c.gate(0b0010, wa, wb)
            return c.gate(0b0001, wa, wb)

        allS = {(): ONE}
        for k_i in range(m - 1): allS[(k_i,)] = vq[k_i]
        for s in range(2, r + 1):
            for E in combinations(range(m - 1), s):
                allS[E] = (lit_and(allS[E[:-1]], vq[E[-1]]), 0)
        u1 = {(): ZERO}
        for k_i in range(m - 1):
            nvq_qq = tail_nvq_qq[k_i] if k_i >= p0_cap else c.gate(0b0100, qq[k_i], vq[k_i][0])
            u1[(k_i,)] = c.AND(vp0, nvq_qq)
        for s in range(2, r + 1):
            for E in combinations(range(m - 1), s):
                u1[E] = c.OR(lit_and((u1[E[:-1]], 0), vq[E[-1]]), lit_and(allS[E[:-1]], (u1[(E[-1],)], 0)))
        parQ = {(): ZERO}
        for k_i in range(m - 1): parQ[(k_i,)] = qq[k_i]
        for s in range(2, r + 1):
            hi = (m - 1) if s >= r - 1 else (m - r + s)
            for E in combinations(range(hi), s):
                if srv == 1 and E[0] >= p0_cap: continue
                parQ[E] = c.XOR(parQ[E[:-1]], qq[E[-1]])
        if srv == 0:
            s0_parq_full = parQ[E_full]
            q1_par = c.XOR(q1_pref, parQ[E_tail])
        betas_drop = []
        for E in subsets:
            s = len(E)
            if s == 0:
                betas_drop.append(g_bit)
            elif s <= r - 2:
                w_a, n_a = allS[E]
                t = c.gate(0b0010, w_a, g_bit) if n_a else c.AND(w_a, g_bit)
                betas_drop.append(c.OR(t, u1[E]))
            elif s == r - 1:
                use_xnor = (((r - 1) & 1) ^ srv) == 1
                if E == E_tail:
                    neg_pref = (((r - 1) & 1) == 1) if srv == 0 else True
                    mult = c.gate(0b0111 if neg_pref else 0b1011, vp0, q1_pref)
                elif E[0] >= p0_cap:
                    if srv == 0:
                        p_adj = c.XNOR(q1_par, parQ[E]) if use_xnor else c.XOR(q1_par, parQ[E])
                        s0_padj_tail[E] = p_adj
                        mult = c.gate(0b1011, vp0, p_adj)
                    else:
                        mult = c.gate(0b0111 if (r & 1) else 0b1011, vp0, s0_padj_tail[E])
                else:
                    p_adj = c.XNOR(q1_par, parQ[E]) if use_xnor else c.XOR(q1_par, parQ[E])
                    mult = c.gate(0b1011, vp0, p_adj)
                w_a, n_a = allS[E]
                t = c.gate(0b0010, w_a, mult) if n_a else c.AND(w_a, mult)
                betas_drop.append(c.OR(t, u1[E]))
            else:
                if srv == 1 and E == E_full:
                    mult = c.gate(0b1011, vp0, s0_parq_full) if (r % 2 == 1) else c.gate(0b0111, vp0, s0_parq_full)
                else:
                    mult = c.gate(0b0111, vp0, parQ[E])
                w_a, n_a = allS[E]
                t = c.gate(0b0010, w_a, mult) if n_a else c.AND(w_a, mult)
                betas_drop.append(c.OR(t, u1[E]))

        last_t1_ov = (q1_pref_mr1, 0) if srv == 0 else (q1_par, 1 - (r & 1))
        ge, dp_pop = _add_threshold_popcount_opt(c, q, D - r, hi_pop, last_t1_ov)

        ge_cnt = {}
        for k_i in range(m - 1): ge_cnt[((k_i,), 1)] = qq[k_i]
        for s in range(2, r + 1):
            pref_E = tuple(range(s))
            for k_i in range(1, s + 1): ge_cnt[(pref_E, k_i)] = dp_pop[(s + 1, k_i + 1)]
        for a, b_i in combinations(range(m - 1), 2):
            E = (a, b_i)
            if E == (0, 1): continue
            ge_cnt[(E, 1)] = c.OR(qq[a], qq[b_i])
            if r >= 3 and b_i < m - 2: ge_cnt[(E, 2)] = c.AND(qq[a], qq[b_i])
        for s in range(3, r + 1):
            pref_E = tuple(range(s))
            for E in combinations(range(m - 1), s):
                if E == pref_E: continue
                E_prev, x = E[:-1], qq[E[-1]]
                ge_cnt[(E, 1)] = c.OR(ge_cnt[(E_prev, 1)], x)
                for k_i in range(2, s):
                    ge_cnt[(E, k_i)] = c.OR(ge_cnt[(E_prev, k_i)], c.AND(ge_cnt[(E_prev, k_i - 1)], x))
                ge_cnt[(E, s)] = c.AND(ge_cnt[(E_prev, s - 1)], x)

        betas_zo = []
        for idx_E, E in enumerate(subsets):
            s = len(E)
            if s == 0: ge_E = ge[D]
            elif s == 1:
                ge_E = c.gate(0b0010, qq[E[0]], ge[D - 1])
                if D + 1 <= m: ge_E = c.OR(ge[D + 1], ge_E)
            elif s == 2:
                p_E = parQ[E] if E in parQ else c.XOR(qq[E[0]], qq[E[1]])
                ge_E = c.AND(p_E, ge[D])
                if D + 2 <= m: ge_E = c.OR(ge[D + 2], ge_E)
                ge_E = c.OR(ge_E, c.gate(0b0010, ge_cnt[(E, 1)], ge[D - 2]))
            else:
                ge_E = ge[D + s] if D + s <= m else ZERO
                for k_i in range(s - 1, -1, -1):
                    thr = D - s + 2 * k_i
                    if thr <= m:
                        term = c.gate(0b0010, ge_cnt[(E, k_i + 1)], ge[thr])
                        ge_E = term if ge_E == ZERO else c.OR(ge_E, term)
            betas_zo.append(c.AND(betas_drop[idx_E], ge_E))
        outs.append(betas_zo)
    return outs[0], outs[1]


def build_zo_reconstruct(m, D, w_rec):
    r = (D - 1) // 2
    B = V(m - 1, r)
    c = Circuit()
    q1 = [c.input() for _ in range(m)]
    vp = [c.input() for _ in range(m)]
    q2 = [c.input() for _ in range(m)]
    copy_bits = [c.input() for _ in range(max(1, (w_rec - 1).bit_length()))]
    a1 = [[c.input() for _ in range(w_rec)] for _ in range(B)]
    a2 = [[c.input() for _ in range(w_rec)] for _ in range(B)]
    b1, b2 = add_zo_drop_p0_betas_both(c, q1, vp, q2, m, D)
    acc = []
    for cp in range(w_rec):
        s_w = c.XOR(c.AND(b1[0], a1[0][cp]), c.AND(b2[0], a2[0][cp]))
        for idx_E in range(1, B):
            term = c.XOR(c.AND(b1[idx_E], a1[idx_E][cp]), c.AND(b2[idx_E], a2[idx_E][cp]))
            s_w = c.XOR(s_w, term)
        acc.append(s_w)
    out = build_mux_tree(c, [[w] for w in acc], copy_bits)[0]
    return c, (q1, vp, q2, copy_bits, a1, a2), out


def GR_zo(m, D, w_rec=W):
    r = (D - 1) // 2
    B = V(m - 1, r)
    return G_beta_zo_drop_p0(m, D) + w_rec * (4 * B - 1) + 3 * (w_rec - 1)


def zo_point(m, D, pid=None):
    r = (D - 1) // 2
    k = m - D
    assert D >= 5 and D % 2 == 1 and D + r <= m <= 2 * D
    B = V(m - 1, r)
    S = W * V(m, k)
    U_bits = W * B
    GA = GA_zo(m, D)
    GP = W * Z_zo(m, D)
    GQ = Q_zo(m, D)
    GR = GR_zo(m, D, W)
    return {
        "id": pid or f"ZO{m}D{D}",
        "n0": W * comb(m, D),
        "s1": [S, B, B, U_bits, GA, GP, m, U_bits],
        "gq": GQ,
        "gr": GR,
        "kc": "p",
        "kp": "p",
    }


# ----------------------------------------------------------------------------- Theorem B: Block-Parallel Antipodal DROP-p0 (m = 2*D - 1, b = 2^s >= 1)
def GA_ap(D):
    r = (D - 1) // 2
    assert D >= 5 and D % 2 == 1
    return 54 if r == 2 else (32 * r - 5)


def build_ap_answer(D):
    """Exact antipodal-folded DROP-p0 address generator for m = 2*D - 1 (shared across all b = 2^s banks!)."""
    m = 2 * D - 1
    r = (D - 1) // 2
    p0_cap = m - r - 1  # = 3 * r
    c = Circuit()
    q = [c.input() for _ in range(m)]
    qm = q[m - 1]
    u0 = [c.XOR(q[p], qm) for p in range(m - 1)]
    nu0 = [c.NOT(u) for u in u0]
    seen = [q[0]]
    for p in range(1, p0_cap):
        seen.append(c.OR(seen[-1], q[p]))
    nqm = c.NOT(qm)
    b10 = {p: c.XNOR(u0[p], seen[p]) for p in range(1, p0_cap)}
    nb10 = {p: c.NOT(b10[p]) for p in range(1, p0_cap)}
    b01 = {p: c.XOR(u0[p], seen[p - 1]) for p in range(1, p0_cap + 1)}
    nb01 = {p: c.NOT(b01[p]) for p in range(1, p0_cap + 1)}
    nand_p = {p: c.NAND(q[p], seen[p - 1]) for p in range(1, p0_cap)}
    b11 = {p: c.XOR(qm, nand_p[p]) for p in range(1, p0_cap)}
    nb11 = {p: c.NOT(b11[p]) for p in range(1, p0_cap)} if r >= 3 else {}
    addrs = []
    flat = []
    for s in range(r + 1):
        for E in combinations(range(m - 1), s):
            E_set = set(E)
            e_last = (m - 2) in E_set
            addr = []
            for p in range(m - 1):
                in_cur = (p < p0_cap) and (p in E_set)
                in_prev = (p > 0) and ((p - 1) in E_set)
                if not in_cur and not in_prev:
                    w = nu0[p] if e_last else u0[p]
                elif in_cur and not in_prev:
                    if p == 0:
                        w = qm if e_last else nqm
                    else:
                        w = nb10[p] if e_last else b10[p]
                elif not in_cur and in_prev:
                    if p <= p0_cap:
                        w = nb01[p] if e_last else b01[p]
                    else:
                        w = u0[p] if e_last else nu0[p]
                else:
                    w = nb11[p] if e_last else b11[p]
                addr.append(w)
            addrs.append((E, addr))
            flat.extend(addr)
    return c, q, addrs, flat


def ap_point(D, s_pow=0, pid=None):
    """Theorem B native point: block-parallel antipodal DROP-p0 (m = 2*D - 1, b = 2^s_pow blocks/eval, w = 32768)."""
    assert D >= 5 and D % 2 == 1 and s_pow >= 0
    m = 2 * D - 1
    r = (D - 1) // 2
    b = 1 << s_pow
    wb = b * W
    B1 = V(m - 1, r)
    S = wb * (1 << (m - 1))
    R = b * B1
    U_bits = wb * B1
    GA = GA_ap(D)  # shared once across all b banks!
    GP = wb * Z_zo(m, D)
    GQ = U(m, D - 1) + m
    GR = G_beta_zo_drop_p0(m, D) + wb * (4 * B1 - 1) + 3 * (wb - 1)
    default_id = f"AP{m}D{D}" if s_pow == 0 else f"AP{m}D{D}_b{b}"
    return {
        "id": pid or default_id,
        "n0": wb * comb(m, D),
        "s1": [S, R, R, U_bits, GA, GP, m, U_bits],
        "gq": GQ,
        "gr": GR,
        "kc": "p",
        "kp": "p",
    }


def zo_ap_mix_point(m1, D1, D2, s2, pid=None):
    """Theorem C native point: 1*ZO(m1, D1) + 1*AP(2*D2 - 1, D2, b=2^s2) direct sum (zero duplicated query-only subcircuits)."""
    p1 = zo_point(m1, D1)
    p2 = ap_point(D2, s2)
    n_mix = p1["n0"] + p2["n0"]
    s1 = [a + b for a, b in zip(p1["s1"], p2["s1"])]
    gq = p1["gq"] + p2["gq"] + ref_E(n_mix, p1["n0"])
    gr = p1["gr"] + p2["gr"] + 3
    b2 = 1 << s2
    default_id = f"ZO{m1}D{D1}_AP{2 * D2 - 1}D{D2}b{b2}"
    return {
        "id": pid or default_id,
        "n0": n_mix,
        "s1": s1,
        "gq": gq,
        "gr": gr,
        "kc": "p",
        "kp": "p",
    }


# ----------------------------------------------------------------------------- native points & nominated direct sums
ZO_PARAMS = [
    (34, 17),  # headline primary component (k=17, r=8)
    (32, 17),  # headline secondary ZO component (k=15, r=8)
    (33, 17),  # k=16, r=8
    (31, 17),  # k=14, r=8
    (30, 15),  # k=15, r=7
]
AP_PARAMS = [
    (15, 0),   # AP29D15 (b=1)
    (15, 1),   # AP29D15_b2 (b=2, headline component)
    (17, 0),   # AP33D17 (b=1)
]


def native_points(k=14):
    pts = [zo_point(m, D) for m, D in ZO_PARAMS]
    for D, sp in AP_PARAMS:
        pts.append(ap_point(D, sp))
    pts.append(zo_ap_mix_point(32, 17, 15, 1))
    return pts


def direct_sums(k=14):
    if k != 14:
        return []
    return [
        {"x": "ZO34D17", "a": 1, "y": "ZO32D17_AP29D15b2", "b": 1},
        {"x": "ZO30D15", "a": 5, "y": "AP33D17", "b": 2},
        {"x": "ZO34D17", "a": 1, "y": "ZO31D17", "b": 3},
    ]


def size_output(k):
    pts = []
    for p in native_points(k):
        pts.append({
            "id": p["id"],
            "n0": str(p["n0"]),
            "s1": [str(v) for v in p["s1"]],
            "gq": str(p["gq"]),
            "gr": str(p["gr"]),
            "kc": p["kc"],
            "kp": p["kp"],
        })
    ds = [{"x": d["x"], "a": str(d["a"]), "y": d["y"], "b": str(d["b"])} for d in direct_sums(k)]
    return {"format": "cdp1", "pts": pts, "direct_sums": ds}


# ----------------------------------------------------------------------------- exhaustive small_case_test
def small_case_test():
    checks = 0
    rng = random.Random(20261231)

    # 1. Theorem A: Pruned Yates Preprocessing Z_zo == D * V(m, k - 1) on (7,5)..(10,5), (10,7)
    for m, D in [(7, 5), (8, 5), (9, 5), (10, 5), (10, 7)]:
        k = m - D
        c, in_wires, outs = build_zo_preprocess_1bit(m, D)
        sz = c.size(outs)
        assert sz == Z_zo(m, D) and sz == len(c.nodes) - len(in_wires)
        checks += 2
        if m <= 9:
            vals = [rng.randint(0, 1) for _ in range(len(in_wires))]
            got = c.evaluate(vals, outs)
            coeff = {y: v for (y, _), v in zip(in_wires, vals)}
            full_mask = (1 << m) - 1
            for y in range(1 << m):
                if y.bit_count() >= D:
                    exp = 0
                    for S_m, v in coeff.items():
                        if (S_m & y) == S_m: exp ^= v
                    assert got[rank_colex_reference(y ^ full_mask, m, k)] == exp
                    checks += 1

    # 2. Theorem A: Colex Answer GA_zo (DIFF == 0, dead == 0, singleton Phase 3) + q = 1^m distinct-block witness
    for m, D in [(7, 5), (8, 5), (9, 5), (10, 5), (10, 7), (11, 7), (12, 7), (13, 7), (14, 7), (13, 9)]:
        k, r = m - D, (D - 1) // 2
        c, q, addrs_by_E, flat_outs, per_leaf = build_zo_answer(m, D)
        sz = c.size(flat_outs)
        assert sz == GA_zo(m, D) and sz == len(c.nodes) - m and set(per_leaf) == {G_adder_colex(m, k)}
        checks += 3
        q_all1 = (1 << m) - 1
        vals1 = c.evaluate([1] * m, flat_outs)
        seen_rks, off = set(), 0
        for E_mask, aw in addrs_by_E.items():
            rk = from_bits(vals1[off:off + len(aw)])
            off += len(aw)
            y = drop_p0_shift_y(q_all1, E_mask, m, D)
            assert y.bit_count() >= D and 0 <= rk < V(m, k) and rk == rank_colex_reference(y ^ q_all1, m, k)
            seen_rks.add(rk)
            checks += 1
        assert len(seen_rks) == V(m - 1, r) <= V(m, k)
        checks += 1
        if m <= 9:
            full_mask = (1 << m) - 1
            for q_int in range(1 << m):
                vals = c.evaluate(bits_of(q_int, m), flat_outs)
                off = 0
                for E_mask, aw in addrs_by_E.items():
                    got = from_bits(vals[off:off + len(aw)])
                    off += len(aw)
                    y = drop_p0_shift_y(q_int, E_mask, m, D)
                    assert got == rank_colex_reference(y ^ full_mask, m, k)
                    checks += 1

    # 3. Theorem A & B: Reconstruct G_beta_zo_drop_p0 + GR_zo on (7,5)..(14,7)
    for m, D in [(7, 5), (8, 5), (9, 5), (10, 5), (10, 7), (11, 7), (12, 7), (13, 7), (14, 7)]:
        c = Circuit()
        q1 = [c.input() for _ in range(m)]
        vp = [c.input() for _ in range(m)]
        q2 = [c.input() for _ in range(m)]
        b1, b2 = add_zo_drop_p0_betas_both(c, q1, vp, q2, m, D)
        outs = b1 + b2
        sz = c.size(outs)
        assert sz == G_beta_zo_drop_p0(m, D) and sz == len(c.nodes) - 3 * m
        checks += 2
        if m <= 10:
            cr, _, rout = build_zo_reconstruct(m, D, 4)
            assert cr.size([rout]) == GR_zo(m, D, 4)
            checks += 1

    # 4. Theorem B: Antipodal Answer circuit GA_ap == 54 (r=2) or 32*r - 5 (r>=3) on D in {5, 7, 9, 11} + exhaustive fold check
    for D in (5, 7, 9, 11):
        m = 2 * D - 1
        ca, qa, addrs, flat = build_ap_answer(D)
        sz = ca.size(flat)
        assert sz == GA_ap(D) and sz == len(ca.nodes) - m
        checks += 2
        if D == 5:
            for q_int in range(1 << m):
                vals = ca.evaluate(bits_of(q_int, m), flat)
                seen_a = set()
                for idx_e, (E, _) in enumerate(addrs):
                    got = vals[idx_e * (m - 1):(idx_e + 1) * (m - 1)]
                    y = drop_p0_shift_y(q_int, sum(1 << e for e in E), m, D)
                    ym = (y >> (m - 1)) & 1
                    exp = [((y >> p) & 1) ^ ym for p in range(m - 1)]
                    assert got == exp
                    seen_a.add(tuple(got))
                    checks += 1
                assert len(seen_a) == V(m - 1, (D - 1) // 2)
                checks += 1

    # 5. Unranker exhaustive 100% input verification + 100% rule-level branch coverage + invariants (I1)-(I3)
    branch_small_cases = [(7, 2), (8, 3), (9, 4), (10, 5), (10, 3), (11, 4), (12, 5), (13, 6), (17, 8), (21, 10)]
    small_branches = {}
    for m, Dp in branch_small_cases:
        bc = {}
        c = Circuit()
        width = max(1, (comb(m, Dp) - 1).bit_length())
        s_w = [c.input() for _ in range(width)]
        trace = [] if (m, Dp) in [(7, 2), (8, 3), (9, 4), (10, 3)] else None
        vp_lits = build_unrank(c, s_w, m, Dp, _trace_out=trace, _branch_counts=bc)
        for k_b, v_b in bc.items(): small_branches[k_b] = small_branches.get(k_b, 0) + v_b
        out_wires = [w for w, _ in vp_lits]
        assert c.size(out_wires) == U(m, Dp) and all(neg == 0 for _, neg in vp_lits)
        total_s = comb(m, Dp)
        for start in range(0, total_s, 4096):
            end = min(total_s, start + 4096); nv = end - start
            in_masks = [0] * width
            for bit in range(width):
                mask = 0
                for idx_i, sv in enumerate(range(start, end)):
                    if (sv >> bit) & 1: mask |= 1 << idx_i
                in_masks[bit] = mask
            out_masks = c.evaluate_bitvec(in_masks, nv, out_wires)
            for idx_i, sv in enumerate(range(start, end)):
                exp = unrank_reference(sv, m, Dp)
                for p in range(m): assert ((out_masks[p] >> idx_i) & 1) == exp[p]
            checks += nv
        if trace is not None:
            for sv in range(total_s):
                target_bits = unrank_reference(sv, m, Dp)
                all_tw = [w for _, Td, sl, _, _, _ in trace for w, _ in list(Td.values()) + list(sl) if w >= 0]
                tvals = dict(zip(all_tw, c.evaluate(bits_of(sv, width), all_tw)))
                def eval_lit(lit):
                    w, ng = lit
                    return (0 if w == ZERO else (1 if w == ONE else tvals[w])) ^ ng
                t_star, r_star = Dp, sv
                for p, Td, sl, biv, pend, w_s in trace:
                    for tk, lit in Td.items(): assert eval_lit(lit) == (1 if tk == t_star else 0)
                    s_bus = sum(eval_lit(sl[j]) << j for j in range(w_s))
                    assert t_star in biv and any(a <= s_bus <= b for a, b in biv[t_star])
                    if t_star >= 1:
                        w_t = min(w_s, max(1, (comb(p + 1, t_star) - 1).bit_length()))
                        sb_mod = s_bus & ((1 << w_t) - 1)
                        assert sb_mod == r_star or any(sb_mod == r_star + (1 << pj) for pj in pend.get(t_star, ()))
                    if target_bits[p]: r_star -= comb(p, t_star); t_star -= 1
                checks += 1

    target_pairs = sorted({(m, m - D) for m, D in ZO_PARAMS} | {(2 * D - 1, D - 1) for D, _ in AP_PARAMS})
    target_branches = {}
    for m, Dp in target_pairs:
        bc = {}; ct = Circuit(); wt = max(1, (comb(m, Dp) - 1).bit_length())
        build_unrank(ct, [ct.input() for _ in range(wt)], m, Dp, _branch_counts=bc)
        for k_b, v_b in bc.items(): target_branches[k_b] = target_branches.get(k_b, 0) + v_b
        cq, _, _, _, _, q2 = build_zo_query(m, m - Dp)
        assert cq.size(q2) == U(m, Dp) + m
        checks += 1
    assert not (set(target_branches) - set(small_branches))
    checks += 1

    # 6. End-to-end 2-server PIR simulation: ZO on (7,5),(8,5),(9,5),(10,7) AND block-parallel AP(D=5, b=2, w=2)
    #    AND Theorem C mix 1*ZO(7,5) + 1*AP(9,5, b=2) at w_rec = 2 across both banks!
    for m, D in [(7, 5), (8, 5), (9, 5), (10, 7)]:
        k, r = m - D, (D - 1) // 2; w_rec = 4; n_blk = comb(m, D)
        cp, in_w, p_outs = build_zo_preprocess_1bit(m, D)
        cq, _, _, _, vp_w, q2_w = build_zo_query(m, D)
        ca, _, addrs_by_E, flat_a, _ = build_zo_answer(m, D)
        cr, _, rout = build_zo_reconstruct(m, D, w_rec)
        rank_of_S = {sum((1 - unrank_reference(si, m, k)[p]) << p for p in range(m)): si for si in range(n_blk)}
        db = [[rng.randint(0, 1) for _ in range(w_rec)] for _ in range(n_blk)]
        table = [[0] * w_rec for _ in range(V(m, k))]
        for bc_i in range(w_rec):
            ov = cp.evaluate([db[rank_of_S[Sm]][bc_i] for Sm, _ in in_w], p_outs)
            for rk, v in enumerate(ov): table[rk][bc_i] = v
        subsets = [sum(1 << e for e in E) for s in range(r + 1) for E in combinations(range(m - 1), s)]
        slice_by_E, off = {}, 0
        for em, aw in addrs_by_E.items():
            slice_by_E[em] = (off, off + len(aw)); off += len(aw)
        w_s = max(1, (n_blk - 1).bit_length())
        for _ in range(30):
            s_idx = rng.randrange(n_blk); c_idx = rng.randrange(w_rec)
            z_bits = [rng.randint(0, 1) for _ in range(m)]
            q_res = cq.evaluate(bits_of(s_idx, w_s) + z_bits, vp_w + q2_w)
            vp_bits, q2_bits = q_res[:m], q_res[m:]
            a1_r = ca.evaluate(z_bits, flat_a); a2_r = ca.evaluate(q2_bits, flat_a)
            a1_b, a2_b = [], []
            for em in subsets:
                sa, sb = slice_by_E[em]
                a1_b.extend(table[from_bits(a1_r[sa:sb])])
                a2_b.extend(table[from_bits(a2_r[sa:sb])])
            got = cr.evaluate(z_bits + vp_bits + q2_bits + bits_of(c_idx, 2) + a1_b + a2_b, [rout])[0]
            assert got == db[s_idx][c_idx]
            checks += 1

    # End-to-end Theorem C mix: 1*ZO(7,5, w=2) + 1*AP(9,5, b=2, w=2 => wb=4)!
    m1, D1, k1, r1 = 7, 5, 2, 2
    D2, m2, r2, b2, w_small = 5, 9, 2, 2, 2
    wb2 = b2 * w_small  # 4
    n1 = w_small * comb(m1, D1)   # 42
    n2 = wb2 * comb(m2, D2)       # 504
    n_mix = n1 + n2               # 546
    l_mix, l1, l2 = index_width(n_mix), index_width(n1), index_width(n2)
    # Build circuits
    cp1, in1, po1 = build_zo_preprocess_1bit(m1, D1)
    cq1, _, _, _, vp1, q21 = build_zo_query(m1, D1)
    ca1, _, ae1, fa1, _ = build_zo_answer(m1, D1)
    cr1, _, ro1 = build_zo_reconstruct(m1, D1, w_small)
    cp2, in2, po2 = build_zo_preprocess_1bit(m2, D2)
    cq2, _, _, _, vp2, q22 = build_zo_query(m2, D2)
    ca2, _, ad2, fa2 = build_ap_answer(D2)
    cr2, _, ro2 = build_zo_reconstruct(m2, D2, wb2)
    ce = Circuit(); xe = [ce.input() for _ in range(l_mix)]
    sub_e, ge_e = add_constant(ce, xe, (1 << l_mix) - n1, l_mix)
    assert ce.size(sub_e + [ge_e]) == ref_E(n_mix, n1)
    db_mix = [rng.randint(0, 1) for _ in range(n_mix)]
    # Preprocess Bank 1 (ZO(7,5), w_small=2)
    rk1 = {sum((1 - unrank_reference(si, m1, k1)[p]) << p for p in range(m1)): si for si in range(comb(m1, D1))}
    tbl1 = [[0] * w_small for _ in range(V(m1, k1))]
    for bc_i in range(w_small):
        ov = cp1.evaluate([db_mix[rk1[Sm] * w_small + bc_i] for Sm, _ in in1], po1)
        for rk, v in enumerate(ov): tbl1[rk][bc_i] = v
    # Preprocess Bank 2 (AP(9,5, b=2), wb2=4): folded table indexed by u in [0, 2^{m2-1})
    rk2 = {sum((1 - unrank_reference(si, m2, D2 - 1)[p]) << p for p in range(m2)): si for si in range(comb(m2, D2))}
    tbl2 = [[0] * wb2 for _ in range(1 << (m2 - 1))]
    full2 = (1 << m2) - 1
    for bc_i in range(wb2):
        ov = cp2.evaluate([db_mix[n1 + rk2[Sm] * wb2 + bc_i] for Sm, _ in in2], po2)
        for u in range(1 << (m2 - 1)):
            y_hi = u if u.bit_count() >= D2 else (u ^ full2)
            tbl2[u][bc_i] = ov[rank_colex_reference(y_hi ^ full2, m2, D2 - 1)]
    subs1 = [sum(1 << e for e in E) for s in range(r1 + 1) for E in combinations(range(m1 - 1), s)]
    sl1, off = {}, 0
    for em, aw in ae1.items(): sl1[em] = (off, off + len(aw)); off += len(aw)
    w_s1 = max(1, (comb(m1, D1) - 1).bit_length())
    w_s2 = max(1, (comb(m2, D2) - 1).bit_length())
    for idx in list(range(n1)) + [n1 + rng.randrange(n2) for _ in range(60)]:
        ib = bits_of(idx, l_mix)
        ev = ce.evaluate(ib, sub_e + [ge_e])
        is_b2 = ev[-1]
        # Bank 1 (even when is_b2 == 1, feed low bits ib[:l1] -> still in-bounds & private!)
        s1_bits = ib[1:1 + w_s1]
        c1_bits = [ib[0]]
        z1_b = [rng.randint(0, 1) for _ in range(m1)]
        qr1 = cq1.evaluate(s1_bits + z1_b, vp1 + q21)
        a11 = ca1.evaluate(z1_b, fa1); a12 = ca1.evaluate(qr1[m1:], fa1)
        b11, b12 = [], []
        for em in subs1:
            sa, sb = sl1[em]
            b11.extend(tbl1[from_bits(a11[sa:sb])]); b12.extend(tbl1[from_bits(a12[sa:sb])])
        out1 = cr1.evaluate(z1_b + qr1[:m1] + qr1[m1:] + c1_bits + b11 + b12, [ro1])[0]
        # Bank 2 (feed ev[:l2])
        s2_bits = ev[2:2 + w_s2]
        c2_bits = ev[:2]
        z2_b = [rng.randint(0, 1) for _ in range(m2)]
        qr2 = cq2.evaluate(s2_bits + z2_b, vp2 + q22)
        a21 = ca2.evaluate(z2_b, fa2); a22 = ca2.evaluate(qr2[m2:], fa2)
        b21, b22 = [], []
        for idx_e in range(len(ad2)):
            u1 = from_bits(a21[idx_e * (m2 - 1):(idx_e + 1) * (m2 - 1)])
            u2 = from_bits(a22[idx_e * (m2 - 1):(idx_e + 1) * (m2 - 1)])
            b21.extend(tbl2[u1]); b22.extend(tbl2[u2])
        out2 = cr2.evaluate(z2_b + qr2[:m2] + qr2[m2:] + c2_bits + b21 + b22, [ro2])[0]
        got = out2 if is_b2 else out1
        assert got == db_mix[idx], f"ZO-AP mix E2E FAIL at idx={idx}"
        checks += 1

    # Verify headline composite GA = GA_zo(32, 17) + GA_ap(15) (zero AP duplication!)
    pm = zo_ap_mix_point(32, 17, 15, 1)
    assert pm["s1"][4] == GA_zo(32, 17) + GA_ap(15)
    checks += 1

    # Verify standalone leaf-adder functional correctness against rank_colex_reference on all 2^m inputs
    for m, D in [(7, 5), (8, 5), (9, 5), (10, 7)]:
        k = m - D
        c_la = Circuit()
        st_in = [(c_la.input(), 0) for _ in range(k)]
        w_by_j = [comb(m - 1, j + 1).bit_length() for j in range(k)]
        A_in = [[(c_la.input(), 0) if any((comb(p, j + 1) >> bit) & 1 for p in range(j + 1, m)) else ZERO_L
                 for bit in range(w_by_j[j])] for j in range(k)]
        bc_la = _colex_bounds_table(m, k)
        b0_la = len(c_la.nodes)
        out_la = _emit_colex_leaf_adder(c_la, m, k, st_in, A_in, bc_la)
        assert c_la.size(out_la) == len(c_la.nodes) - b0_la == G_adder_colex(m, k)
        for v_int in range(1 << m):
            wt = v_int.bit_count()
            st_vals = [1 if wt == j else 0 for j in range(k)]
            a_vals = []
            ps = [p for p in range(m) if (v_int >> p) & 1]
            for j in range(k):
                val = comb(ps[j], j + 1) if j < len(ps) else 0
                for bit in range(w_by_j[j]):
                    if A_in[j][bit] != ZERO_L:
                        a_vals.append((val >> bit) & 1)
            got_la = from_bits(c_la.evaluate(st_vals + a_vals, out_la))
            assert got_la == rank_colex_reference(v_int, m, k)
            checks += 1

    # Verify every nominated direct sum at k=14 covers >= 10^14 and satisfies 0.5n <= S <= 1000n
    sz14 = size_output(14)
    by_id = {pt["id"]: pt for pt in sz14["pts"]}
    n14 = 10**14
    for ds in sz14["direct_sums"]:
        a_c, b_c = int(ds["a"]), int(ds["b"])
        px, py = by_id[ds["x"]], by_id[ds["y"]]
        cov = a_c * int(px["n0"]) + b_c * int(py["n0"])
        st1 = a_c * int(px["s1"][0]) + b_c * int(py["s1"][0])
        st2 = a_c * int(px.get("s2", px["s1"])[0]) + b_c * int(py.get("s2", py["s1"])[0])
        assert cov >= n14, f"direct sum {ds} cov {cov} < 10^14"
        assert n14 // 2 <= max(st1, st2) <= 1000 * n14, f"direct sum {ds} S out of bounds"
        checks += 1
    return {"passed": True, "checks": checks}


def main():
    req = json.load(sys.stdin)
    mode = req.get("mode")
    if mode == "small_case_test":
        out = small_case_test()
    elif mode == "size":
        out = size_output(int(req["k"]))
    else:
        raise ValueError(f"unknown mode: {mode}")
    json.dump(out, sys.stdout)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
