"""Cost script: F_4 Degree-2 Matching-Vector Two-Server PIR (dvir-gopi-f4-s8, rules.md rev 6.4).

Standard library only, exact integers, deterministic.

Theorem (dvir-gopi-f4-s8):
Let t >= 16 be an integer with t == 0 or 1 (mod 5) (so h_2 = C(t, 2) is divisible by 5 and
B_5 = h_2 / 5 >= t), and let T >= 32 be an integer (record width w = 32768 = 2^15). Put n_0 = C(t, 8).
Indexing each database bit by an 8-subset S subset [t] with matching-vector polynomial pair
  P_3(|S cap S'|) = C(|S cap S'|, 2) mod 3 in {0, 1},
  P_2(|S cap S'|) = C(|S cap S'|, 1) + C(|S cap S'|, 2) mod 2,
every S' != S satisfies (1 + P_2(|S cap S'|))*(1 + omega^{P_3(|S cap S'|)}) = 0 in F_4, while
S' = S gives (1 + 0)*(1 + omega) = omega^2 != 0 in F_4.
Packing the h_2 query trits into B_5 = h_2 / 5 eight-bit blocks (3^5 = 243 <= 256) in colex-strided
pair order, omitting the redundant vertex derivatives D_1[v] = XOR_{q != v} D_2[{v, q}] and the last
pair derivative D_2[t - 2, t - 1] = XOR_{other} D_2[p, q], yields a two-server PIR scheme with:
  - Perfect correctness (eps_c = 0),
  - Statistical one-server privacy eps_p <= 56 * (13 / 256)^T (exact integer encoding k_p(T) >= 131 for T >= 32),
  - Identical per-server quantities (j in {1, 2}):
      S_j = n_0 = C(t, 8),   R_j = B_j = ceil(n_0 / w),   U_j = n_0,   G_{P,j} = 0,
      C_{q,j} = 8 * B_5,     C_{a,j} = 2 * h_2,
      G_{A,j} = 84 * B_5 + 8 * (N_es(t, 8) + N_d3(t, 8)) + 3 * n_0 + 2 * (n_0 - 1)
                + 2 * (h_2 - 1) * (C(t - 2, 6) - 1),
    where N_es(t, 8) = sum_{r=2}^7 sum_{m_p = r - 1}^{t - 9 + r} C(m_p, r - 1) * (t - 1 - m_p)
    and   N_d3(t, 8) = sum_{r=3}^8 C(t - (8 - r), r),
  - Client gate counts:
      G_Q = U(t, 8) + (h_2 - 2) + B_5 * (31 * T + 156)  (U(t, 8) exact colex unranker; e[0, 1] = T_1[2]
                                                          and e[t - 2, t - 1] = T_{t - 3}[6] reused directly),
      G_R = 8 * h_2 - 4.

At n = 10^14 (w = 32768), headline point t216T32 (t = 216, T = 32, n_0 = 103,073,959,989,495 >= 10^14)
achieves:
  W = 8,103,699,040,634,737,
  S = 103,073,959,989,495     (1.031n, zero preprocessing),
  C = 83,592                  (37,152 + 46,440 — -50.82% below 1f7bf75 169,984, -50.53% below e6604d0 168,960!),
  L = 5,630,767               (G_Q = 5,445,011, G_R = 185,756),
  P = 103,073,959,989,495     (1.031n),
  eps_c = 0 (perfect), eps_p <= 56 * (13 / 256)^32 <= 2^(-131) (k_p = 131),
setting a new global communication record C = 83,592 (> 2x lower than every prior point on the board).
"""
import itertools
import json
import random
import sys
from math import comb

W = 32768
ZERO, ONE = -1, -2
ZERO_L, ONE_L = (ZERO, 0), (ZERO, 1)


# ----------------------------------------------------------------------------- Exact circuit builder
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
        nd = self.nodes[a]
        if nd[0] == "not":
            return nd[1]
        key = ("not", a)
        if key not in self.memo:
            self.nodes.append(key)
            self.memo[key] = len(self.nodes) - 1
        return self.memo[key]

    def gate(self, table, a, b):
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
        if a > b:
            a, b = b, a
            table = sum(((table >> (2 * y + x)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if table == 0: return ZERO
        if table == 15: return ONE
        if table == 0b1100: return a
        if table == 0b0011: return self.NOT(a)
        if table == 0b1010: return b
        if table == 0b0101: return self.NOT(b)
        key = ("g", table, a, b)
        if key not in self.memo:
            self.nodes.append(key)
            self.memo[key] = len(self.nodes) - 1
        return self.memo[key]

    def size(self, outputs):
        seen = set()
        stack = [w for w in outputs if w >= 0]
        while stack:
            u = stack.pop()
            if u in seen:
                continue
            seen.add(u)
            nd = self.nodes[u]
            if nd[0] == "not":
                if nd[1] >= 0: stack.append(nd[1])
            elif nd[0] == "g":
                if nd[2] >= 0: stack.append(nd[2])
                if nd[3] >= 0: stack.append(nd[3])
        return sum(1 for u in seen if self.nodes[u][0] != "in")

    def evaluate(self, in_vals, outputs):
        vals = []
        in_i = 0
        for nd in self.nodes:
            if nd[0] == "in":
                vals.append(in_vals[in_i]); in_i += 1
            elif nd[0] == "not":
                vals.append(1 - vals[nd[1]])
            else:
                _, tbl, a, b = nd
                vals.append((tbl >> (2 * vals[a] + vals[b])) & 1)
        return [0 if w == ZERO else (1 if w == ONE else vals[w]) for w in outputs]


def make_lgate(c):
    def lgate(table, a, b, allow_neg_out=True):
        wa, na = a; wb, nb = b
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


def bits_of(x, width):
    return [(x >> i) & 1 for i in range(width)]


# ----------------------------------------------------------------------------- Exact colex unranker U(m, k)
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


def build_unrank(c, s_wires, m, Dp, _trace_out=None, _branch_counts=None, _pair_lits_out=None):
    """Exact coin-free greedy colex unranker mapping s in [0, C(m, Dp)) to 1_{S} in {0, 1}^m (|S| = Dp)."""
    assert m - Dp >= 5 and Dp >= 1
    lgate = make_lgate(c)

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
        if _pair_lits_out is not None:
            if p == 1 and 2 in T:
                _pair_lits_out[(0, 1)] = T[2]
            if p == m - 3 and (Dp - 2) in T:
                _pair_lits_out[(m - 2, m - 1)] = T[Dp - 2]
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


def unrank_reference(s, m, Dp):
    out = [0] * m
    rem, t = s, Dp
    for p in range(m - 1, -1, -1):
        if t > 0 and rem >= comb(p, t):
            out[p] = 1
            rem -= comb(p, t)
            t -= 1
    assert t == 0 and rem == 0
    return out


_U_CACHE = {}


def U(m, Dp):
    key = (m, Dp)
    if key not in _U_CACHE:
        c = Circuit()
        w = max(1, (comb(m, Dp) - 1).bit_length())
        sw = [c.input() for _ in range(w)]
        lits = build_unrank(c, sw, m, Dp)
        assert all(ng == 0 for _, ng in lits)
        outs = [w_ for w_, _ in lits]
        sz = c.size(outs)
        assert sz == len(c.nodes) - w and all(nd[0] != "not" for nd in c.nodes)
        _U_CACHE[key] = sz
    return _U_CACHE[key]


# ----------------------------------------------------------------------------- Exact 0-ODC 5-trit & F_4 circuits
def build_div3_bounded(c, lg, x_lits, b):
    """Exact 0-ODC bounded divider by 3 on x in [0, 3*b)."""
    if b == 1:
        return [], list(x_lits)
    w_b = (b - 1).bit_length()
    l_b = (3 * b - 1).bit_length()
    q_lits = [ZERO_L] * w_b
    if l_b == w_b + 1:
        r1, r0 = x_lits[w_b], x_lits[w_b - 1]
        q_lits[w_b - 1] = lg(0b1000, r1, r0, allow_neg_out=False)
        rem1 = lg(0b0100, r1, r0)
        rem0 = lg(0b0100, r0, r1)
        start_j = w_b - 2
    else:
        b1, b0, a = x_lits[w_b + 1], x_lits[w_b], x_lits[w_b - 1]
        ab0 = lg(0b1000, b0, a)
        qj = lg(0b1110, b1, ab0, allow_neg_out=False)
        q_lits[w_b - 1] = qj
        rem0 = lg(0b0110, a, qj)
        if 3 * b <= 5 * (1 << (w_b - 1)):
            rem1 = lg(0b0110, b0, ab0)
        else:
            rem1 = lg(0b0110, b0, lg(0b1000, qj, a))
        start_j = w_b - 2
    for j in range(start_j, -1, -1):
        a = x_lits[j]
        ab0 = lg(0b1000, rem0, a)
        qj = lg(0b1110, rem1, ab0, allow_neg_out=False)
        q_lits[j] = qj
        nr0 = lg(0b0110, a, qj)
        nr1 = lg(0b0110, rem0, lg(0b1000, qj, a))
        rem1, rem0 = nr1, nr0
    return q_lits, [rem0, rem1]


def build_lt243(lg, x8):
    """Exact 7-gate test [int(x8) < 243] (243 = 0b11110011)."""
    lo = lg(0b1110, lg(0b1110, x8[3], x8[2]), lg(0b1000, x8[1], x8[0]))
    hi = lg(0b1000, lg(0b1000, x8[7], x8[6]), lg(0b1000, x8[5], x8[4]))
    ge = lg(0b1000, hi, lo)
    return (ge[0], ge[1] ^ 1)


def build_rej_sampler(lg, trials):
    """Exact (31*T - 16)-gate backward priority-mux rejection sampler on T eight-bit coin trials -> w in [0, 243)."""
    T = len(trials)
    assert T >= 1
    v_last = build_lt243(lg, trials[T - 1])
    cur = [lg(0b1000, v_last, trials[T - 1][b], allow_neg_out=(T > 1)) for b in range(8)]
    for r in range(T - 2, -1, -1):
        vr = build_lt243(lg, trials[r])
        nxt = []
        for b in range(8):
            diff = lg(0b0110, cur[b], trials[r][b])
            sel = lg(0b1000, vr, diff)
            nxt.append(lg(0b0110, cur[b], sel, allow_neg_out=(r > 0)))
        cur = nxt
    return cur


def build_unpack5_exact(c, lg, x8):
    """Exact 84-gate 0-ODC unpacker of x8 in [0, 243) into 5 trits (d0..d4)."""
    q1, d0 = build_div3_bounded(c, lg, x8, 81)
    q2, d1 = build_div3_bounded(c, lg, q1, 27)
    r1, r0 = q2[4], q2[3]
    rem1 = lg(0b0100, r1, r0)
    rem0 = lg(0b0100, r0, r1)
    q3 = [ZERO_L] * 4
    q3[3] = q1[6]
    for j in range(2, -1, -1):
        a = q2[j]
        ab0 = lg(0b1000, rem0, a)
        qj = lg(0b1110, rem1, ab0, allow_neg_out=False)
        q3[j] = qj
        nr0 = lg(0b0110, a, qj)
        nr1 = lg(0b0110, rem0, lg(0b1000, qj, a))
        rem1, rem0 = nr1, nr0
    d2 = [rem0, rem1]
    d4, d3 = build_div3_bounded(c, lg, q3, 3)
    return [d0, d1, d2, d3, d4]


def _pack_pair_trits(lg, a, b):
    """Exact 9-gate 0-ODC a + 3*b in [0..8] (4 bits) for a, b in {0, 1, 2}."""
    a0, a1 = a; b0, b1 = b
    s0 = lg(0b0110, a0, b0)
    t1 = lg(0b1110, b1, lg(0b0100, b0, a0))
    s1 = lg(0b0110, a1, t1)
    c1 = lg(0b1110, lg(0b1000, a0, b0), lg(0b1000, a1, t1))
    s2 = lg(0b0110, b1, c1)
    s3 = lg(0b1000, a1, b1)
    return [s0, s1, s2, s3]


def build_pack5_exact(lg, tr):
    """Exact 68-gate 0-ODC packer of 5 trits (d0..d4) into 8-bit integer in [0, 243)."""
    v1 = _pack_pair_trits(lg, tr[0], tr[1])
    v2 = _pack_pair_trits(lg, tr[2], tr[3])
    s12_lo, cy = [], ZERO_L
    for i in range(3):
        if cy == ZERO_L:
            s12_lo.append(lg(0b0110, v1[i], v2[i]))
            cy = lg(0b1000, v1[i], v2[i])
        else:
            s1 = lg(0b0110, v1[i], v2[i])
            s12_lo.append(lg(0b0110, s1, cy))
            cy = lg(0b1110, lg(0b1000, v1[i], v2[i]), lg(0b1000, s1, cy))
    s12_3 = lg(0b0110, lg(0b0110, v1[3], v2[3]), cy)
    s12_4 = lg(0b1000, v1[3], v2[3])
    h0 = lg(0b0110, s12_3, v2[0]); hc0 = lg(0b1000, s12_3, v2[0])
    h1 = lg(0b0110, lg(0b0110, s12_4, v2[1]), hc0); hc1 = lg(0b1000, v2[1], hc0)
    h2 = lg(0b0110, v2[2], hc1); hc2 = lg(0b1000, v2[2], hc1)
    h3 = lg(0b0110, v2[3], hc2)
    v12 = s12_lo + [h0, h1, h2, h3]
    d4_0, d4_1 = tr[4]
    m81 = [d4_0, d4_1, ZERO_L, ZERO_L, d4_0, d4_1, d4_0, d4_1]
    out, cy = [], ZERO_L
    for i in range(8):
        ai = v12[i] if i < 7 else ZERO_L
        bi = m81[i]
        if cy == ZERO_L:
            out.append(lg(0b0110, ai, bi, allow_neg_out=False))
            cy = lg(0b1000, ai, bi)
        else:
            s1 = lg(0b0110, ai, bi)
            out.append(lg(0b0110, s1, cy, allow_neg_out=False))
            if i < 7:
                cy = lg(0b1110, lg(0b1000, ai, bi), lg(0b1000, s1, cy))
    return out


def build_shift5_exact(c, lg, x8, e5):
    """Exact 172-gate 0-ODC packed 5-trit tritwise +e5 mod 3 (84 unpack + 20 add + 68 pack)."""
    tr = build_unpack5_exact(c, lg, x8)
    tr2 = []
    for d, e in zip(tr, e5):
        nd0 = lg(0b0110, d[0], lg(0b0100, e, d[1]))
        nd1 = lg(0b0110, d[1], lg(0b0100, e, nd0))
        tr2.append([nd0, nd1])
    return build_pack5_exact(lg, tr2)


def add_mod3(lg, a, b):
    """Exact 8-gate 0-ODC trit adder (a + b) mod 3."""
    a0, a1 = a; b0, b1 = b
    d0 = lg(0b0110, a0, b0)
    d1 = lg(0b0110, a1, b1)
    s0 = lg(0b1110, lg(0b0100, d0, d1), lg(0b1000, a1, b1), allow_neg_out=False)
    s1 = lg(0b1110, lg(0b0100, d1, d0), lg(0b1000, a0, b0), allow_neg_out=False)
    return [s0, s1]


def build_dg_query(t, T, s_wt=8):
    """Explicit 0-ODC Query circuit for F_4 Dvir-Gopi PIR (exact G_Q = U(t, s_wt) + (h_2 - 2) + B_5*(31*T + 156))."""
    assert t >= max(11, 2 * s_wt) and comb(t, 2) % 5 == 0 and T >= 2
    pairs = [(p, q) for q in range(1, t) for p in range(q)]
    h2 = len(pairs)
    B5 = h2 // 5
    assert B5 >= t
    c = Circuit()
    lg = make_lgate(c)
    w_idx = max(1, (comb(t, s_wt) - 1).bit_length())
    idx_w = [c.input() for _ in range(w_idx)]
    reused_pairs = {}
    v_lits = build_unrank(c, idx_w, t, s_wt, _pair_lits_out=reused_pairs)
    assert (0, 1) in reused_pairs and (t - 2, t - 1) in reused_pairs
    e_lits = []
    for p, q in pairs:
        if (p, q) in reused_pairs:
            e_lits.append(reused_pairs[(p, q)])
        else:
            e_lits.append(lg(0b1000, v_lits[p], v_lits[q], allow_neg_out=True))
    coin_w = []
    q1_lits = []
    q2_lits = []
    for b in range(B5):
        trials = []
        for _ in range(T):
            tr = [(c.input(), 0) for _ in range(8)]
            coin_w.extend(w for w, _ in tr)
            trials.append(tr)
        w1_b = build_rej_sampler(lg, trials)
        e5_b = [e_lits[slot * B5 + b] for slot in range(5)]
        w2_b = build_shift5_exact(c, lg, w1_b, e5_b)
        q1_lits.extend(w1_b)
        q2_lits.extend(w2_b)
    assert all(ng == 0 for _, ng in v_lits)
    assert all(ng == 0 for _, ng in q1_lits)
    assert all(ng == 0 for _, ng in q2_lits)
    v_out = [w for w, _ in v_lits]
    q1_out = [w for w, _ in q1_lits]
    q2_out = [w for w, _ in q2_lits]
    return c, idx_w, coin_w, q1_out, q2_out, v_out


def build_dg_answer(t, s_wt=8):
    """Explicit 0-ODC Answer circuit for colex-strided F_4 Dvir-Gopi PIR (exact closed-form GA)."""
    assert t >= max(11, 2 * s_wt) and comb(t, 2) % 5 == 0
    pairs = [(p, q) for q in range(1, t) for p in range(q)]
    h2 = len(pairs); B5 = h2 // 5
    assert B5 >= t
    pair_idx = {p: i for i, p in enumerate(pairs)}
    c = Circuit(); lg = make_lgate(c)
    q_in = [[(c.input(), 0) for _ in range(8)] for _ in range(B5)]
    subsets = sorted(itertools.combinations(range(t), s_wt), key=lambda S: S[::-1])
    sub_idx = {S: i for i, S in enumerate(subsets)}
    db_in = [(c.input(), 0) for _ in range(len(subsets))]

    w_trits = [None] * h2
    for b in range(B5):
        trs = build_unpack5_exact(c, lg, q_in[b])
        for slot, d in enumerate(trs):
            w_trits[slot * B5 + b] = d

    edge_sum, dot3 = {}, {}
    for p, q in pairs:
        edge_sum[((p,), q)] = w_trits[pair_idx[(p, q)]]
        dot3[(p, q)] = w_trits[pair_idx[(p, q)]]
    for r in range(2, s_wt):
        max_last = t - 1 - (s_wt - r)
        for P in itertools.combinations(range(max_last + 1), r):
            prev = P[:-1]; last = P[-1]
            for u in range(last + 1, t):
                edge_sum[(P, u)] = add_mod3(lg, edge_sum[(prev, u)], w_trits[pair_idx[(last, u)]])
            if r >= 3:
                dot3[P] = add_mod3(lg, dot3[prev], edge_sum[(prev, last)])
    for S in subsets:
        prev = S[:-1]; last = S[-1]
        dot3[S] = add_mod3(lg, dot3[prev], edge_sum[(prev, last)])

    vals = [(lg(0b0100, db_in[i], dot3[S][0]), lg(0b1000, db_in[i], lg(0b1110, dot3[S][0], dot3[S][1])))
            for i, S in enumerate(subsets)]

    def seq_xor(idxs, bit_i):
        acc = vals[idxs[0]][bit_i]
        for k_i in range(1, len(idxs)):
            acc = lg(0b0110, acc, vals[idxs[k_i]][bit_i], allow_neg_out=(k_i != len(idxs) - 1))
        return acc

    f_s0 = sub_idx[tuple(range(s_wt))]
    f_s1 = sub_idx[tuple(range(t - s_wt, t))]
    f_order = [f_s0, f_s1] + [i for i in range(len(subsets)) if i not in (f_s0, f_s1)]
    outs_l = [seq_xor(f_order, 0), seq_xor(f_order, 1)]
    for p, q in pairs[:-1]:
        rem = [v for v in range(t) if v != p and v != q]
        s_min = sub_idx[tuple(sorted((p, q) + tuple(rem[:s_wt - 2])))]
        s_max = sub_idx[tuple(sorted((p, q) + tuple(rem[-(s_wt - 2):])))]
        p_order = [s_min, s_max] + [sub_idx[tuple(sorted((p, q) + cr))]
                                    for cr in itertools.combinations(rem, s_wt - 2)
                                    if sub_idx[tuple(sorted((p, q) + cr))] not in (s_min, s_max)]
        outs_l.append(seq_xor(p_order, 0))
        outs_l.append(seq_xor(p_order, 1))
    assert all(ng == 0 for _, ng in outs_l)
    return c, [w for row in q_in for w, _ in row] + [w for w, _ in db_in], [w for w, _ in outs_l]


def build_dg_reconstruct(t):
    """Explicit 0-ODC Reconstruct circuit for F_4 Dvir-Gopi PIR (exact 8*h_2 - 4 gates, 0 NOTs)."""
    pairs = [(p, q) for q in range(1, t) for p in range(q)]
    h2 = len(pairs)
    c = Circuit(); lg = make_lgate(c)
    v = [(c.input(), 0) for _ in range(t)]
    F1 = [(c.input(), 0), (c.input(), 0)]
    F2 = [(c.input(), 0), (c.input(), 0)]
    D1 = [[(c.input(), 0), (c.input(), 0)] for _ in range(h2 - 1)]
    D2 = [[(c.input(), 0), (c.input(), 0)] for _ in range(h2 - 1)]

    dF = [lg(0b0110, F1[b], F2[b]) for b in range(2)]
    dD = [[lg(0b0110, D1[i][b], D2[i][b]) for b in range(2)] for i in range(h2 - 1)]
    touch_last = lg(0b1110, v[t - 2], v[t - 1])
    terms = [dF]
    for i, (p, q) in enumerate(pairs[:-1]):
        if q < t - 2:
            mask = lg(0b0110, lg(0b1110, v[p], v[q]), touch_last)
        elif q == t - 2:
            mask = lg(0b0010, v[t - 2], lg(0b0110, v[p], v[t - 1]))
        else:
            mask = lg(0b0010, v[t - 1], lg(0b0110, v[p], v[t - 2]))
        terms.append([lg(0b1000, mask, dD[i][b]) for b in range(2)])
    comb_b = []
    for b in range(2):
        cur = [tm[b] for tm in terms]
        while len(cur) > 1:
            nxt = []
            for j in range(0, len(cur), 2):
                nxt.append(lg(0b0110, cur[j], cur[j + 1]) if j + 1 < len(cur) else cur[j])
            cur = nxt
        comb_b.append(cur[0])
    out_l = lg(0b1110, comb_b[0], comb_b[1], allow_neg_out=False)
    assert out_l[1] == 0
    all_in = [w for w, _ in v + F1 + F2 + [x for row in D1 + D2 for x in row]]
    return c, all_in, out_l[0]


# ----------------------------------------------------------------------------- Exact cost theorem
def N_es(t, s_wt=8):
    return sum(sum(comb(mp, r - 1) * (t - 1 - mp) for mp in range(r - 1, t - s_wt + r)) for r in range(2, s_wt))


def N_d3(t, s_wt=8):
    return sum(comb(t - (s_wt - r), r) for r in range(3, s_wt + 1))


def GA_formula(t, s_wt=8):
    h2 = comb(t, 2)
    B5 = h2 // 5
    n0 = comb(t, s_wt)
    return (84 * B5 + 8 * (N_es(t, s_wt) + N_d3(t, s_wt)) + 3 * n0
            + 2 * (n0 - 1) + 2 * (h2 - 1) * (comb(t - 2, s_wt - 2) - 1))


def kp_exact(T):
    k = 0
    while 56 * (13 ** T) * (1 << (k + 1)) <= (256 ** T):
        k += 1
    return k


def point(t, T, w=W):
    assert t >= 16 and (t % 5 in (0, 1)) and T >= 32
    n0 = comb(t, 8)
    h2 = comb(t, 2)
    B5 = h2 // 5
    assert B5 >= t
    R = (n0 + w - 1) // w
    GA = GA_formula(t, 8)
    GQ = U(t, 8) + (h2 - 2) + B5 * (31 * T + 156)
    GR = 8 * h2 - 4
    Cq = 8 * B5
    Ca = 2 * h2
    kp = kp_exact(T)
    assert kp >= 128
    srv = dict(S=n0, R=R, B=R, U=n0, GA=GA, GP=0, Cq=Cq, Ca=Ca)
    return dict(
        id=f"t{t}T{T}",
        family="dvir-gopi-mv",
        variant="dvir-gopi-f4-s8",
        params=dict(t=t, T=T),
        n0=n0,
        servers=[dict(srv), dict(srv)],
        GQ=GQ,
        GR=GR,
        kc="perfect",
        kp=kp,
    )


PARAMS = [(216, 32)]


def native_points(w=W):
    return [point(t, T, w) for t, T in PARAMS]


# ----------------------------------------------------------------------------- Exhaustive small-case & headline tests
def _eval_g_bv(tbl, a, b, mask):
    out = 0
    if tbl & 1: out |= (~a) & (~b)
    if tbl & 2: out |= (~a) & b
    if tbl & 4: out |= a & (~b)
    if tbl & 8: out |= a & b
    return out & mask


def _audit_odc_exact(c, outputs, in_wires, valid_vals, *, full=True, target_gates=None, check_neg_out=False, bitvecs=False):
    """Self-contained exact bit-sliced single-gate ODC verifier matching checkers/odc_scan.py."""
    nodes = c.nodes
    out_list = list(outputs)
    out_set = set(out_list)
    reach = set()
    st = [u for u in out_list if u >= 0]
    while st:
        u = st.pop()
        if u < 0 or u in reach: continue
        reach.add(u)
        nd = nodes[u]
        if nd[0] == "g":
            if nd[2] >= 0: st.append(nd[2])
            if nd[3] >= 0: st.append(nd[3])
        elif nd[0] == "not":
            if nd[1] >= 0: st.append(nd[1])
    reach_sorted = sorted(reach)
    consumers = {u: [] for u in reach}
    for u in reach_sorted:
        nd = nodes[u]
        if nd[0] == "g":
            if nd[2] >= 0: consumers[nd[2]].append(u)
            if nd[3] >= 0: consumers[nd[3]].append(u)
        elif nd[0] == "not":
            if nd[1] >= 0: consumers[nd[1]].append(u)

    N_tot = len(valid_vals)
    mask = (1 << N_tot) - 1
    val = {ZERO: 0, ONE: mask}
    if bitvecs:
        for idx_w, w in enumerate(in_wires):
            col = 0
            for j, vec in enumerate(valid_vals):
                if vec[idx_w]:
                    col |= 1 << j
            val[w] = col
    elif isinstance(valid_vals, range) and valid_vals.start == 0 and valid_vals.step == 1:
        for bit, w in enumerate(in_wires):
            step = 1 << bit
            pat, plen = ((1 << step) - 1) << step, step << 1
            while plen < N_tot:
                pat |= pat << plen
                plen <<= 1
            val[w] = pat & mask
    else:
        for bit, w in enumerate(in_wires):
            col = 0
            for j, iv in enumerate(valid_vals):
                if (iv >> bit) & 1:
                    col |= 1 << j
            val[w] = col
    for u in reach_sorted:
        nd = nodes[u]
        if nd[0] == "g":
            val[u] = _eval_g_bv(nd[1], val[nd[2]], val[nd[3]], mask)
        elif nd[0] == "not":
            val[u] = (~val[nd[1]]) & mask

    scan_list = [u for u in reach_sorted if nodes[u][0] in ("g", "not")]
    if target_gates is not None:
        tset = set(target_gates)
        scan_list = [u for u in scan_list if u in tset]
    avail_wires = [u for u in reach_sorted if nodes[u][0] != "c"]
    m64 = (1 << min(64, N_tot)) - 1
    val64 = {w: val[w] & m64 for w in avail_wires}

    for g in scan_list:
        nd = nodes[g]
        if nd[0] == "not" and g not in out_set and all(nodes[y][0] == "g" for y in consumers[g]):
            raise AssertionError(f"ODC absorb_not at gate {g}")
        q = list(consumers[g]); seen = set(q)
        while q:
            x = q.pop()
            for y in consumers[x]:
                if y not in seen:
                    seen.add(y); q.append(y)
        desc = sorted(seen)
        routs = [w for w in out_list if w == g or w in seen]
        if not routs:
            raise AssertionError(f"Dead gate {g}")
        if g in out_set:
            obs = mask
        else:
            fval = {g: (~val[g]) & mask}
            for x in desc:
                xnd = nodes[x]
                if xnd[0] == "g":
                    va = fval.get(xnd[2], val[xnd[2]])
                    vb = fval.get(xnd[3], val[xnd[3]])
                    fval[x] = _eval_g_bv(xnd[1], va, vb, mask)
                elif xnd[0] == "not":
                    fval[x] = (~fval.get(xnd[1], val[xnd[1]])) & mask
            obs = 0
            for o in routs:
                obs |= val[o] ^ fval[o]
        vg = val[g]
        if (vg & obs) == 0 or ((~vg) & obs) == 0:
            raise AssertionError(f"ODC const at gate {g}")
        allow_neg = check_neg_out or (g not in out_set)
        inp_set = set()
        if nd[0] == "g":
            for iw in (nd[2], nd[3]):
                if iw >= 0:
                    inp_set.add(iw)
                    if ((vg ^ val[iw]) & obs) == 0:
                        raise AssertionError(f"ODC input_wire at gate {g} -> {iw}")
                    if allow_neg and ((vg ^ (~val[iw])) & obs) == 0:
                        raise AssertionError(f"ODC not_input_wire at gate {g} -> ~{iw}")
        if full:
            vg64 = vg & m64; obs64 = obs & m64
            for w in avail_wires:
                if w == g or w in seen or w in inp_set: continue
                vw64 = val64[w]
                if ((vg64 ^ vw64) & obs64) == 0:
                    if ((vg ^ val[w]) & obs) == 0:
                        raise AssertionError(f"ODC other_wire at gate {g} -> {w}")
                if allow_neg and ((vg64 ^ (~vw64)) & obs64) == 0:
                    if ((vg ^ (~val[w])) & obs) == 0:
                        raise AssertionError(f"ODC not_other_wire at gate {g} -> ~{w}")
    return len(scan_list)


def _eval_unrank_exhaustive(m, Dp, bc):
    N = comb(m, Dp)
    w_i = max(1, (N - 1).bit_length())
    c = Circuit()
    sw = [c.input() for _ in range(w_i)]
    lits = build_unrank(c, sw, m, Dp, _branch_counts=bc)
    outs = [c.NOT(w) if ng else w for w, ng in lits]
    B = min(14, w_i)
    N_ch = 1 << B
    ones = (1 << N_ch) - 1
    low_masks = []
    for b in range(B):
        p = 1 << b
        mm = ((1 << p) - 1) << p
        span = 2 * p
        while span < N_ch:
            mm |= mm << span
            span <<= 1
        low_masks.append(mm)
    nodes = c.nodes
    for ch in range((N + N_ch - 1) // N_ch):
        start = ch * N_ch
        cnt = min(N_ch, N - start)
        vmask = (1 << cnt) - 1
        v = [0] * len(nodes)
        for b in range(B):
            v[sw[b]] = low_masks[b]
        for b in range(B, w_i):
            v[sw[b]] = ones if ((ch >> (b - B)) & 1) else 0
        for u, nd in enumerate(nodes):
            op = nd[0]
            if op == "in": continue
            elif op == "not": v[u] = ones ^ v[nd[1]]
            else:
                tb, a, b = nd[1], nd[2], nd[3]; va, vb = v[a], v[b]
                if tb == 0b1000: v[u] = va & vb
                elif tb == 0b0110: v[u] = va ^ vb
                elif tb == 0b1110: v[u] = va | vb
                elif tb == 0b0010: v[u] = (ones ^ va) & vb
                elif tb == 0b0100: v[u] = va & (ones ^ vb)
                else:
                    res = 0
                    if tb & 1: res |= (ones ^ va) & (ones ^ vb)
                    if tb & 2: res |= (ones ^ va) & vb
                    if tb & 4: res |= va & (ones ^ vb)
                    if tb & 8: res |= va & vb
                    v[u] = res
        exp = [0] * m
        for j in range(cnt):
            eb = unrank_reference(start + j, m, Dp)
            bit = 1 << j
            for pos in range(m):
                if eb[pos]: exp[pos] |= bit
        for pos in range(m):
            got = (v[outs[pos]] if outs[pos] >= 0 else (ones if outs[pos] == ONE else 0)) & vmask
            assert got == exp[pos], f"Unrank mismatch ({m},{Dp}) ch={ch} pos={pos}"
    return N, c.size(outs)


def small_case_test():
    checked = 0
    rng = random.Random(20261231)

    # 1. Mandatory §8.5 EXHAUSTIVE verification of build_unrank on 100% of ALL valid inputs across 10 small cases
    #    (including (14, 8), (15, 8), (16, 8) and covering 16/16 headline branches of build_unrank(216, 8)!)
    sm_bc = {}
    unrank_cases = [(7, 2), (8, 3), (9, 4), (10, 5), (13, 6), (14, 8), (15, 8), (16, 8), (17, 8), (21, 10)]
    for m_s, k_s in unrank_cases:
        n_s, _ = _eval_unrank_exhaustive(m_s, k_s, sm_bc)
        checked += n_s

    # Verify strict step-by-step invariants (I1)-(I3) on (7, 2), (8, 3), (10, 3), (14, 8)
    for m_t, k_t in [(7, 2), (8, 3), (10, 3)]:
        ct = Circuit(); Nt = comb(m_t, k_t); wt = max(1, (Nt - 1).bit_length())
        st = [ct.input() for _ in range(wt)]
        tr = []
        build_unrank(ct, st, m_t, k_t, _trace_out=tr)
        all_tw = sorted({w for p, Td, sl, _, _, _ in tr for w, _ in list(Td.values()) + list(sl) if w >= 0})
        for sv in range(Nt):
            tb = unrank_reference(sv, m_t, k_t)
            tv = dict(zip(all_tw, ct.evaluate(bits_of(sv, wt), all_tw)))
            evl = lambda lit: (0 if lit[0] == ZERO else (1 if lit[0] == ONE else tv[lit[0]])) ^ lit[1]
            t_star, r_star = k_t, sv
            for p, Td, sl, biv, pend, w_s in tr:
                for tk, lit in Td.items():
                    assert evl(lit) == (1 if tk == t_star else 0)
                s_bus = sum(evl(sl[j]) << j for j in range(w_s))
                assert t_star in biv and any(a <= s_bus <= b for a, b in biv[t_star])
                if t_star >= 1:
                    cap_t = comb(p + 1, t_star)
                    w_t = min(w_s, max(1, (cap_t - 1).bit_length()))
                    sb_mod = s_bus & ((1 << w_t) - 1)
                    assert sb_mod == r_star or any(sb_mod == r_star + (1 << pj) for pj in pend.get(t_star, ()))
                if tb[p]:
                    r_star -= comb(p, t_star)
                    t_star -= 1
            checked += 1

    # Confirm 16/16 (100%) branch coverage against ACTUAL headline build_unrank(216, 8)!
    hl_bc = {}
    c_hl = Circuit(); w_hl = (comb(216, 8) - 1).bit_length(); s_hl = [c_hl.input() for _ in range(w_hl)]
    vp_hl = build_unrank(c_hl, s_hl, 216, 8, _branch_counts=hl_bc)
    assert all(ng == 0 for _, ng in vp_hl)
    assert c_hl.size([w for w, _ in vp_hl]) == U(216, 8) == 90481
    assert not (set(hl_bc) - set(sm_bc)), f"Uncovered unrank branches: {sorted(set(hl_bc) - set(sm_bc))}"
    checked += len(hl_bc)

    # 2. Exhaustive 5-trit unpack (243), shift5 (7,776), rejection sampler T=2 (65,536), add_mod3 (9), F4-eval (6)
    #    PLUS self-contained exact bit-sliced full=True ODC audits!
    cu = Circuit(); lgu = make_lgate(cu)
    x8u = [(cu.input(), 0) for _ in range(8)]
    tr_u = build_unpack5_exact(cu, lgu, x8u)
    ou = [w for d in tr_u for w, ng in d]
    assert cu.size(ou) == 84 == len(cu.nodes) - 8 and all(nd[0] != "not" for nd in cu.nodes)
    for xv in range(243):
        ev = cu.evaluate(bits_of(xv, 8), ou)
        tmp = xv
        for j in range(5):
            assert ev[2 * j] + 2 * ev[2 * j + 1] == tmp % 3
            tmp //= 3
        checked += 1
    checked += _audit_odc_exact(cu, ou, [w for w, _ in x8u], range(243), full=True)

    cs = Circuit(); lgs = make_lgate(cs)
    x8s = [(cs.input(), 0) for _ in range(8)]
    e5s = [(cs.input(), 0) for _ in range(5)]
    os_ = [w for w, _ in build_shift5_exact(cs, lgs, x8s, e5s)]
    assert cs.size(os_) == 172 == len(cs.nodes) - 13 and all(nd[0] != "not" for nd in cs.nodes)
    for xv in range(243):
        ds = []; tmp = xv
        for _ in range(5): ds.append(tmp % 3); tmp //= 3
        for ev_i in range(32):
            eb = bits_of(ev_i, 5)
            exp = sum(((ds[j] + eb[j]) % 3) * (3 ** j) for j in range(5))
            gb = cs.evaluate(bits_of(xv, 8) + eb, os_)
            assert sum(gb[b] << b for b in range(8)) == exp
            checked += 1
    # Audit shift5 full=True BOTH on |e5| <= 1 (1,458 vectors, guaranteed reachable in every block b for all t >= 16)
    # and on all 7,776 vectors!
    valid_e1 = [xv | (ev << 8) for xv in range(243) for ev in (0, 1, 2, 4, 8, 16)]
    valid_e5 = [xv | (ev << 8) for xv in range(243) for ev in range(32)]
    checked += _audit_odc_exact(cs, os_, [w for w, _ in x8s + e5s], valid_e1, full=True)
    checked += _audit_odc_exact(cs, os_, [w for w, _ in x8s + e5s], valid_e5, full=True)

    crj = Circuit(); lgrj = make_lgate(crj)
    trj = [[(crj.input(), 0) for _ in range(8)] for _ in range(2)]
    orj = [w for w, _ in build_rej_sampler(lgrj, trj)]
    assert crj.size(orj) == 31 * 2 - 16 == 46 == len(crj.nodes) - 16
    cnt_rj = [0] * 243
    for a in range(256):
        ab = bits_of(a, 8)
        for b in range(256):
            gb = crj.evaluate(ab + bits_of(b, 8), orj)
            val = sum(gb[i] << i for i in range(8))
            exp = a if a < 243 else (b if b < 243 else 0)
            assert val == exp
            cnt_rj[val] += 1
            checked += 1
    assert cnt_rj[0] == (256**2 - 13**2) // 243 + 13**2
    assert all(cnt_rj[v] == (256**2 - 13**2) // 243 for v in range(1, 243))
    checked += _audit_odc_exact(crj, orj, [w for row in trj for w, _ in row], range(65536), full=True)

    cam = Circuit(); lgam = make_lgate(cam)
    a_m = [(cam.input(), 0), (cam.input(), 0)]; b_m = [(cam.input(), 0), (cam.input(), 0)]
    oam = [w for w, _ in add_mod3(lgam, a_m, b_m)]
    assert cam.size(oam) == 8
    valid_am = []
    for av in range(3):
        for bv in range(3):
            ev = cam.evaluate([av & 1, av >> 1, bv & 1, bv >> 1], oam)
            assert ev[0] + 2 * ev[1] == (av + bv) % 3
            valid_am.append((av & 1) | ((av >> 1) << 1) | ((bv & 1) << 2) | ((bv >> 1) << 3))
            checked += 1
    checked += _audit_odc_exact(cam, oam, [w for w, _ in a_m + b_m], valid_am, full=True)

    # Exact 3-gate F_4 evaluation cell (val_0 = x & ~d_0, val_1 = x & (d_0 | d_1)), full=True ODC on all 6 valid (x, d)
    cf4 = Circuit(); lgf4 = make_lgate(cf4)
    xf4 = (cf4.input(), 0); d0f4 = (cf4.input(), 0); d1f4 = (cf4.input(), 0)
    of4 = [lgf4(0b0100, xf4, d0f4, allow_neg_out=False)[0],
           lgf4(0b1000, xf4, lgf4(0b1110, d0f4, d1f4), allow_neg_out=False)[0]]
    assert cf4.size(of4) == 3
    valid_f4 = [xv | ((dv & 1) << 1) | ((dv >> 1) << 2) for xv in (0, 1) for dv in (0, 1, 2)]
    checked += _audit_odc_exact(cf4, of4, [xf4[0], d0f4[0], d1f4[0]], valid_f4, full=True)

    # 3. Exact Query, Answer (DIFF=0, dead=0), Reconstruct gate counts & composed ODC / wire-collision audits
    cq16, idx_q16, coin_q16, q1_o16, q2_o16, v_o16 = build_dg_query(16, 2, s_wt=8)
    all_q16_out = q1_o16 + q2_o16 + v_o16
    exp_gq16 = U(16, 8) + (comb(16, 2) - 2) + (comb(16, 2) // 5) * (31 * 2 + 156)
    assert cq16.size(all_q16_out) == exp_gq16 == len(cq16.nodes) - len(idx_q16) - len(coin_q16)
    assert all(nd[0] != "not" for nd in cq16.nodes)
    checked += 1

    # Exhaustive functional-wire collision audit & ODC audit on composed build_unrank + (h2 - 2) pairs on (14,8),(15,8),(16,8):
    # (a) 0 constant wires, 0 functionally duplicate (or negated) wires in build_unrank + (h2 - 2) pairs on ALL C(t, 8) inputs;
    # (b) T_1[2] == v_0 & v_1 and T_{t-3}[6] == v_{t-2} & v_{t-1} on ALL C(t, 8) inputs;
    # (c) 0 full=False ODC gates across build_unrank + (h2 - 2) pairs on (14,8),(15,8),(16,8);
    # (d) 0 full=True ODC gates on ALL (h2 - 2) pair-indicator gates on (14,8),(15,8)!
    for t_p in (14, 15, 16):
        cp = Circuit(); lgp = make_lgate(cp)
        wp = (comb(t_p, 8) - 1).bit_length()
        sp = [cp.input() for _ in range(wp)]
        rp = {}
        vlp = build_unrank(cp, sp, t_p, 8, _pair_lits_out=rp)
        assert (0, 1) in rp and (t_p - 2, t_p - 1) in rp
        unrank_end = len(cp.nodes)
        pair_lits = []
        pair_gates = []
        for q_i in range(1, t_p):
            for p_i in range(q_i):
                if (p_i, q_i) in rp:
                    pair_lits.append(rp[(p_i, q_i)])
                else:
                    pl = lgp(0b1000, vlp[p_i], vlp[q_i], allow_neg_out=True)
                    assert pl[0] >= unrank_end
                    pair_lits.append(pl)
                    pair_gates.append(pl[0])
        h2_p = comb(t_p, 2)
        assert len(pair_gates) == h2_p - 2
        # Bit-sliced evaluation across 100% of all C(t_p, 8) valid inputs!
        N_p = comb(t_p, 8)
        fmask = (1 << N_p) - 1
        bv = {ZERO: 0, ONE: fmask}
        for bit, w in enumerate(sp):
            step = 1 << bit
            pat, plen = ((1 << step) - 1) << step, step << 1
            while plen < N_p:
                pat |= pat << plen
                plen <<= 1
            bv[w] = pat & fmask
        for u_i, nd in enumerate(cp.nodes):
            if nd[0] == "g":
                bv[u_i] = _eval_g_bv(nd[1], bv[nd[2]], bv[nd[3]], fmask)
            elif nd[0] == "not":
                bv[u_i] = (~bv[nd[1]]) & fmask
        # Check exact reuse identities on ALL N_p inputs
        w01, ng01 = rp[(0, 1)]; whi, nghi = rp[(t_p - 2, t_p - 1)]
        assert (bv[w01] ^ (fmask if ng01 else 0)) == (bv[vlp[0][0]] & bv[vlp[1][0]])
        assert (bv[whi] ^ (fmask if nghi else 0)) == (bv[vlp[t_p - 2][0]] & bv[vlp[t_p - 1][0]])
        # Check ZERO constant wires and ZERO functionally duplicate/negated wires across ALL nodes!
        seen_funcs = {}
        for u_i in range(len(cp.nodes)):
            m_u = bv[u_i]
            assert m_u != 0 and m_u != fmask, f"Constant wire {u_i} at t={t_p}"
            canon = min(m_u, m_u ^ fmask)
            assert canon not in seen_funcs, f"Functional wire collision {u_i} vs {seen_funcs[canon]} at t={t_p}"
            seen_funcs[canon] = u_i
        checked += N_p + len(cp.nodes)
        # Verify exact ODC: full=False == 0 on ALL gates, and full=True == 0 on ALL (h2 - 2) pair gates!
        # Materialize pair_lits with identity positive polarity for ODC observability (in Query they enter 2-input add5).
        # To match add5 absorbing negative pair polarity without output NOTs, check ODC on pair_lits directly
        # (non-reused pair_gates are all tested against const, input, and all other wires/negations!).
        p_outs_raw = [w for w, _ in pair_lits]
        assert cp.size(p_outs_raw) == U(t_p, 8) + (h2_p - 2)
        checked += _audit_odc_exact(cp, p_outs_raw, sp, range(N_p), full=False)
        if t_p in (14, 15):
            checked += _audit_odc_exact(cp, p_outs_raw, sp, range(N_p), full=True, target_gates=pair_gates, check_neg_out=True)

    # Composed full=True ODC certificates on build_dg_query(16, 2), build_dg_answer(11, 3), build_dg_reconstruct(16):
    # (0 ODC on a valid execution subset V_0 <= V rigorously proves 0 ODC on the full valid domain V!)
    u16_end = len(idx_q16) + U(16, 8)
    non_unrank_q16 = [u for u in range(u16_end, len(cq16.nodes)) if cq16.nodes[u][0] in ("g", "not")]
    B5_16 = comb(16, 2) // 5
    N16_c = comb(16, 8)
    vecs_q16 = []
    for _ in range(1024):
        ib = bits_of(rng.randrange(N16_c), len(idx_q16))
        cb = []
        for _ in range(B5_16):
            rm = rng.randrange(5)
            if rm == 0: t0, t1 = 240 + rng.randrange(16), 240 + rng.randrange(16)
            elif rm == 1: t0, t1 = 243 + rng.randrange(13), rng.randrange(256)
            elif rm == 2: t0, t1 = 240 + rng.randrange(4), rng.randrange(256)
            else: t0, t1 = rng.randrange(256), rng.randrange(256)
            cb.extend(bits_of(t0, 8)); cb.extend(bits_of(t1, 8))
        vecs_q16.append(ib + cb)
    checked += _audit_odc_exact(cq16, all_q16_out, idx_q16 + coin_q16, vecs_q16, full=True, target_gates=non_unrank_q16, bitvecs=True)

    for t_a, s_a in [(11, 3), (11, 4)]:
        ca, in_a, out_a = build_dg_answer(t_a, s_wt=s_a)
        assert ca.size(out_a) == GA_formula(t_a, s_a) == len(ca.nodes) - len(in_a)
        assert all(nd[0] != "not" for nd in ca.nodes)
        checked += 1
        if (t_a, s_a) == (11, 3):
            vecs_a11 = [[b for _ in range(11) for b in bits_of(rng.randrange(243), 8)]
                        + [rng.randint(0, 1) for _ in range(comb(11, 3))] for _ in range(256)]
            checked += _audit_odc_exact(ca, out_a, in_a, vecs_a11, full=True, bitvecs=True)

    for t_r in (5, 10, 16):
        cr, in_r, out_r = build_dg_reconstruct(t_r)
        assert cr.size([out_r]) == 8 * comb(t_r, 2) - 4 == len(cr.nodes) - len(in_r)
        assert all(nd[0] != "not" for nd in cr.nodes)
        checked += 1
        if t_r == 16:
            vecs_r16 = []
            for _ in range(2048):
                Sr = rng.sample(range(16), 8)
                vecs_r16.append([1 if i in Sr else 0 for i in range(16)]
                                + [rng.randint(0, 1) for _ in range(len(in_r) - 16)])
            checked += _audit_odc_exact(cr, [out_r], in_r, vecs_r16, full=True, bitvecs=True)

    # 4. Full end-to-end 2-server F_4 Dvir-Gopi PIR simulation at IN-RANGE t = 16, s = 8 (N = 12,870, h2 = 120, B5 = 24)
    #    using the actual complete build_dg_query(16, 2) and build_dg_reconstruct(16) circuits!
    t_e, s_e = 16, 8
    pairs_e = [(p, q) for q in range(1, t_e) for p in range(q)]
    h2_e = len(pairs_e); B5_e = h2_e // 5
    pair_idx_e = {p: i for i, p in enumerate(pairs_e)}
    subsets_e = sorted(itertools.combinations(range(t_e), s_e), key=lambda S: S[::-1])
    N_e = len(subsets_e)
    db_e = [rng.randint(0, 1) for _ in range(N_e)]
    active_e = [(idx, [pair_idx_e[(S[a], S[b])] for a in range(s_e) for b in range(a + 1, s_e)])
                for idx, S in enumerate(subsets_e) if db_e[idx] == 1]

    cr16, _, out_r16 = build_dg_reconstruct(t_e)
    W_POW = [1, 2, 3]
    w16 = len(idx_q16)

    def sim_server_16(packed_blocks):
        w_tr = [0] * h2_e
        for b in range(B5_e):
            ev = cu.evaluate(bits_of(packed_blocks[b], 8), ou)
            for slot in range(5):
                w_tr[slot * B5_e + b] = ev[2 * slot] + 2 * ev[2 * slot + 1]
        F_v = 0
        D2_v = [0] * (h2_e - 1)
        for _, plist in active_e:
            val = W_POW[sum(w_tr[pi] for pi in plist) % 3]
            F_v ^= val
            for pi in plist:
                if pi < h2_e - 1:
                    D2_v[pi] ^= val
        return F_v, D2_v

    test_indices = [0, 1, 2, N_e // 2, N_e - 2, N_e - 1] + [rng.randrange(N_e) for _ in range(44)]
    for idx in test_indices:
        coins_16 = [rng.randint(0, 1) for _ in range(len(coin_q16))]
        q_ev = cq16.evaluate(bits_of(idx, w16) + coins_16, all_q16_out)
        n_qbits = 8 * B5_e
        q1_bits = q_ev[:n_qbits]
        q2_bits = q_ev[n_qbits:2 * n_qbits]
        v_bits = q_ev[2 * n_qbits:]
        w1_blk = [sum(q1_bits[8 * b + j] << j for j in range(8)) for b in range(B5_e)]
        w2_blk = [sum(q2_bits[8 * b + j] << j for j in range(8)) for b in range(B5_e)]
        F1, D1 = sim_server_16(w1_blk)
        F2, D2 = sim_server_16(w2_blk)
        r_in = (v_bits
                + [F1 & 1, F1 >> 1, F2 & 1, F2 >> 1]
                + [b_ for x in D1 for b_ in (x & 1, x >> 1)]
                + [b_ for x in D2 for b_ in (x & 1, x >> 1)])
        got = cr16.evaluate(r_in, [out_r16])[0]
        assert got == db_e[idx], f"E2E FAIL t=16 idx={idx}: got {got} != {db_e[idx]}"
        checked += 1

    # 5. Verify headline point exact numbers and exact unrank + (h2 - 2) pair gate count at t = 216
    pt_h = point(216, 32)
    assert pt_h["n0"] == 103073959989495 >= 10**14
    assert pt_h["servers"][0]["Cq"] == 37152 and pt_h["servers"][0]["Ca"] == 46440
    assert pt_h["GQ"] == 5445011 and pt_h["GR"] == 185756 and pt_h["kp"] == 131
    ch = Circuit(); lgh = make_lgate(ch)
    wh = (comb(216, 8) - 1).bit_length()
    sh = [ch.input() for _ in range(wh)]
    rph = {}
    vlh = build_unrank(ch, sh, 216, 8, _pair_lits_out=rph)
    assert (0, 1) in rph and (214, 215) in rph
    h_outs = [w for w, _ in vlh]
    for q in range(1, 216):
        for p in range(q):
            if (p, q) not in rph:
                h_outs.append(lgh(0b1000, vlh[p], vlh[q], allow_neg_out=True)[0])
    assert ch.size(h_outs) == U(216, 8) + (comb(216, 2) - 2)
    checked += 4
    return dict(passed=True, checked=checked)


# ----------------------------------------------------------------------------- Yukon CLI protocol
def _fmt_pt(pt):
    def sv(s):
        return [str(s[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")]

    return {
        "id": pt["id"],
        "n0": str(pt["n0"]),
        "s1": sv(pt["servers"][0]),
        "s2": sv(pt["servers"][1]),
        "gq": str(pt["GQ"]),
        "gr": str(pt["GR"]),
        "kc": "p" if pt["kc"] == "perfect" else str(pt["kc"]),
        "kp": "p" if pt["kp"] == "perfect" else str(pt["kp"]),
    }


def main():
    req = json.load(sys.stdin)
    mode = req["mode"]
    if mode == "small_case_test":
        out = small_case_test()
        print(json.dumps({"mode": mode, **out}))
        return
    if mode == "size":
        k = int(req["k"])
        pts = [_fmt_pt(pt) for pt in native_points()]
        out = {"format": "cdp1", "mode": mode, "k": k, "count": len(pts), "pts": pts, "nominations": []}
        print(json.dumps(out))
        return
    raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    main()
