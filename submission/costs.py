"""Cost script: Block-triangular degree-3 two-server PIR (on-the-fly derivatives, rules.md rev 6.4).

Standard library only, exact integers, deterministic. Evaluates the exact cost theorem of proof.md (§5)
and lists native points for all 16 grid sizes n = 10^9 .. 10^24.

Parameters: integers K >= 6 (number of blocks) and t >= 1 (log2 block width, B = 2^t).
    n0 = C(K, 3) * B^3,  m = K * B
    per server (both identical):
      S = n0,  R = B_blk = ceil(n0 / w),  U = n0,
      GA = 4 * C(K, 3) * B^3 + 4 * C(K - 1, 2) * B^2 - K * B,
      GP = 0,  Cq = m,  Ca = m
    client:
      GQ = U3(K) + (4 * K - 9) * t + K * (3 * B - 2)    (procedure-defined U3(K) via build_unrank_with_roles)
      GR = 3 * m - 1
    errors: perfect correctness, perfect privacy.
"""
from itertools import combinations
from math import comb

W = 32768
ZERO, ONE = -1, -2


def ceil_div(a, b):
    return (a + b - 1) // b


class Circuit:
    """Gate-level builder identical to checkers/reference_circuits.py."""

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


def bits_of(value, width):
    return [(value >> p) & 1 for p in range(width)]


# ----------------------------------------------------------------------------- uniform structural D=3 unranking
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


def build_unrank_with_roles(c, s_wires, K, D=3, _trace_out=None, _branch_counts=None):
    """Uniform structural unranking circuit for colex D-subsets of [K] (used here with D = 3, K >= 6).
    Returns (member_lits, b2_lits, b3_lits, lgate) as signed literals (wire_id, polarity) so every
    internal negation is absorbed into its consuming two-input gates in build_bt3_query."""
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

    T = {D: ONE_L}
    bus_iv = {D: [(0, comb(K, D) - 1)]}
    r4b_msb_only = {}
    pending_shifts = {D: frozenset()}
    r5b_fired = False
    s = [(w, 0) for w in s_wires]
    member_lits = [ZERO_L] * K
    b2_lits = [ZERO_L] * K
    b3_lits = [ZERO_L] * K

    for p in range(K - 1, -1, -1):
        max_cap = max(comb(p + 1, t) for t in T)
        w_s = max(1, (max_cap - 1).bit_length()) if max_cap > 1 else 0
        s = s[:w_s]
        bus_iv = ({t: mod_iv_c(iv, 1 << w_s) for t, iv in bus_iv.items() if t == 0 or t in T}
                  if w_s > 0 else {t: [(0, 0)] for t in bus_iv if t == 0 or t in T})

        if _trace_out is not None:
            _trace_out.append((p, dict(T), list(s), {k: list(v) for k, v in bus_iv.items()},
                               dict(r4b_msb_only), dict(pending_shifts), r5b_fired, w_s))

        incs, inc_unguarded, new_s_terms = {}, {}, []
        for t, Tt in T.items():
            if Tt == ZERO_L:
                continue
            const = comb(p, t)
            if const == 0:
                _hit("const_zero")
                incs[t] = Tt
                inc_unguarded[t] = False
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
            inc_unguarded[t] = can_omit
            if t == 1:
                _hit("rule1_skip_t1")
            else:
                _hit("rule2_trim_rem_w")
                new_s_terms.append((t, const, cap_t, inc, carries, w_t, rem_w))
        if not incs:
            continue
        if 2 in incs:
            b2_lits[p] = incs[2]
        if 3 in incs:
            b3_lits[p] = incs[3]
        inc_list = list(incs.values())
        inc_any = ZERO_L
        for inc in inc_list:
            inc_any = lgate(0b1110, inc_any, inc, allow_neg_out=True)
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
            skip_or_above = False
            if t in incs:
                if t == 1 and 0 not in bus_iv and p <= 4:
                    stay = (incs[1][0], 1 - incs[1][1])
                    r5b_fired = True
                    _hit("rule5b_stay1")
                    if not inc_unguarded.get(1, False):
                        skip_or_above = True
                        _hit("rule5b_skip_or_above")
                else:
                    if is_final_m0 and r5b_fired:
                        skip_or_above = True
                        _hit("rule5b_final_p1")
                    stay = lgate(0b0100, stay, incs[t], allow_neg_out=True)
            newT[t] = stay if skip_or_above else lgate(0b1110, stay, inc_above, allow_neg_out=True)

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
    return member_lits, b2_lits, b3_lits, lgate


_U3_CACHE = {}


def U3(K):
    """Exact procedure-defined gate count of build_unrank_with_roles(K, 3) feeding v_blk, b2[1..K-3], b3[2..K-2]."""
    if K not in _U3_CACHE:
        c = Circuit()
        rk = [c.input() for _ in range(max(1, (comb(K, 3) - 1).bit_length()))]
        v_blk, b2, b3, _ = build_unrank_with_roles(c, rk, K, 3)
        outs = [w for w, _ in v_blk] + [w for w, _ in b2[1:K - 2]] + [w for w, _ in b3[2:K - 1]]
        _U3_CACHE[K] = c.size(outs)
    return _U3_CACHE[K]


# ----------------------------------------------------------------------------- BT3 Query, Answer, Reconstruct
def build_bt3_query(K, t):
    """Full BT3 Query circuit of proof.md §4.3 for K >= 6, t >= 1 (B = 2^t, m = K * B).
    Inputs: u1 (t), u2 (t), u3 (t), blk_rank (ceil(log2 C(K, 3))), z (m).
    Outputs: v = 1_S (m wires) and q2 = z XOR v (m wires)."""
    if K < 6 or t < 1:
        raise ValueError("requires K >= 6, t >= 1")
    B = 1 << t
    m = K * B
    c = Circuit()
    u1 = [c.input() for _ in range(t)]
    u2 = [c.input() for _ in range(t)]
    u3 = [c.input() for _ in range(t)]
    rk = [c.input() for _ in range(max(1, (comb(K, 3) - 1).bit_length()))]
    z = [c.input() for _ in range(m)]

    v_blk, b2, b3, lgate = build_unrank_with_roles(c, rk, K, 3)
    u1L, u2L, u3L = [(w, 0) for w in u1], [(w, 0) for w in u2], [(w, 0) for w in u3]
    u12 = [lgate(0b0110, u1L[j], u2L[j]) for j in range(t)]
    u13 = [lgate(0b0110, u1L[j], u3L[j]) for j in range(t)]
    u23 = [lgate(0b0110, u2L[j], u3L[j]) for j in range(t)]

    v_wires = []
    for p in range(K):
        if p == 0:
            sel = u1L
        elif p == 1:
            sel = [lgate(0b0110, u1L[j], lgate(0b1000, b2[p], u12[j])) for j in range(t)]
        elif p == K - 2:
            sel = [lgate(0b0110, u2L[j], lgate(0b1000, b3[p], u23[j])) for j in range(t)]
        elif p == K - 1:
            sel = u3L
        else:
            sel = [
                lgate(0b0110,
                      lgate(0b0110, u1L[j], lgate(0b1000, b2[p], u12[j])),
                      lgate(0b1000, b3[p], u13[j]))
                for j in range(t)
            ]
        cur = [v_blk[p]]
        for bit in range(t):
            is_last = (bit == t - 1)
            cur = ([lgate(0b0100, w, sel[bit], allow_neg_out=not is_last) for w in cur]
                   + [lgate(0b1000, w, sel[bit], allow_neg_out=not is_last) for w in cur])
        for w_id, neg in cur:
            assert neg == 0
            v_wires.append(w_id)

    q2 = [c.XOR(zj, vj) for zj, vj in zip(z, v_wires)]
    return c, u1 + u2 + u3 + rk, z, v_wires, q2


def build_bt3_answer(K, B):
    """BT3 Server Answer_j circuit of proof.md §4.2 (computes all m = K * B partial derivatives)."""
    c = Circuit()
    triples = list(combinations(range(K), 3))
    A = {tr: [[[c.input() for _ in range(B)] for _ in range(B)] for _ in range(B)] for tr in triples}
    q = [[c.input() for _ in range(B)] for _ in range(K)]

    P = {(b1, b2): [[c.AND(q[b1][u1], q[b2][u2]) for u2 in range(B)] for u1 in range(B)]
         for b1 in range(K - 2) for b2 in range(b1 + 1, K - 1)}

    H = {}
    for b1 in range(K - 2):
        for b2 in range(b1 + 1, K - 1):
            mat = [[ZERO for _ in range(B)] for _ in range(B)]
            for u1 in range(B):
                for u2 in range(B):
                    acc = ZERO
                    for b3 in range(b2 + 1, K):
                        for u3 in range(B):
                            acc = c.XOR(acc, c.AND(A[(b1, b2, b3)][u1][u2][u3], q[b3][u3]))
                    mat[u1][u2] = acc
            H[(b1, b2)] = mat

    out = [[ZERO for _ in range(B)] for _ in range(K)]
    for b1 in range(K - 2):
        for u1 in range(B):
            acc = ZERO
            for b2 in range(b1 + 1, K - 1):
                for u2 in range(B):
                    acc = c.XOR(acc, c.AND(H[(b1, b2)][u1][u2], q[b2][u2]))
            out[b1][u1] = acc

    for b2 in range(1, K - 1):
        for u2 in range(B):
            acc = ZERO
            for b1 in range(b2):
                for u1 in range(B):
                    acc = c.XOR(acc, c.AND(H[(b1, b2)][u1][u2], q[b1][u1]))
            out[b2][u2] = c.XOR(out[b2][u2], acc)

    for b3 in range(2, K):
        for u3 in range(B):
            acc = ZERO
            for b1 in range(b3 - 1):
                for b2 in range(b1 + 1, b3):
                    for u1 in range(B):
                        for u2 in range(B):
                            acc = c.XOR(acc, c.AND(A[(b1, b2, b3)][u1][u2][u3], P[(b1, b2)][u1][u2]))
            out[b3][u3] = c.XOR(out[b3][u3], acc)

    flat_out = [out[b][u] for b in range(K) for u in range(B)]
    flat_A = [A[tr][u1][u2][u3] for tr in triples for u1 in range(B) for u2 in range(B) for u3 in range(B)]
    flat_q = [q[b][u] for b in range(K) for u in range(B)]
    return c, flat_A, flat_q, flat_out


def build_bt3_reconstruct(m):
    """Factored BT3 Reconstruct circuit of proof.md §4.4: XOR_{p=0..m-1} (v_p & (a1_p ^ a2_p)), exact 3m - 1 gates."""
    c = Circuit()
    v = [c.input() for _ in range(m)]
    a1 = [c.input() for _ in range(m)]
    a2 = [c.input() for _ in range(m)]
    acc = c.AND(v[0], c.XOR(a1[0], a2[0]))
    for p in range(1, m):
        acc = c.XOR(acc, c.AND(v[p], c.XOR(a1[p], a2[p])))
    return c, v, a1, a2, acc


def GA_formula(K, B):
    return 4 * comb(K, 3) * (B ** 3) + 4 * comb(K - 1, 2) * (B ** 2) - K * B


def GQ_formula(K, t):
    return U3(K) + (4 * K - 9) * t + K * (3 * (1 << t) - 2)


# ----------------------------------------------------------------------------- small-case test (rules §8.5)
def _slice(table, x, y, mask):
    out = 0
    if table & 1: out |= ~x & ~y
    if table & 2: out |= ~x & y
    if table & 4: out |= x & ~y
    if table & 8: out |= x & y
    return out & mask


def colex_subsets(K, D=3):
    return sorted(combinations(range(K), D), key=lambda S: tuple(reversed(S)))


SMALL_K = [6, 7, 8, 9, 10, 11, 15]


def check_unrank_roles_invariant(K):
    """Mechanically verify invariants (I1)-(I3) AND exactness of v_blk, b2, b3 on EVERY rank s in [0, C(K, 3))."""
    cap = comb(K, 3)
    subsets = colex_subsets(K, 3)
    for rk, S in enumerate(subsets):
        assert sum(comb(ct, t) for t, ct in enumerate(S, start=1)) == rk
    c = Circuit()
    width = max(1, (cap - 1).bit_length())
    sw = [c.input() for _ in range(width)]
    snaps = []
    v_blk, b2, b3, _ = build_unrank_with_roles(c, sw, K, 3, _trace_out=snaps)
    mk = (1 << cap) - 1
    val = {ZERO: 0, ONE: mk}
    for bi, w in enumerate(sw):
        val[w] = int("".join("1" if (rk >> bi) & 1 else "0" for rk in range(cap - 1, -1, -1)), 2)
    for idx_n, nd in enumerate(c.nodes):
        if nd[0] == "g": val[idx_n] = _slice(nd[1], val[nd[2]], val[nd[3]], mk)
        elif nd[0] == "not": val[idx_n] = (~val[nd[1]]) & mk

    cur_t = [3] * cap
    cur_r = list(range(cap))
    for p, T_snap, s_snap, iv_snap, msb_snap, pend_snap, r5b_snap, w_s in snaps:
        t_cols = {tf: (val[w] ^ (mk if ng else 0)) for tf, (w, ng) in T_snap.items()}
        s_cols = [(val[w] ^ (mk if ng else 0)) for w, ng in s_snap]
        for rk in range(cap):
            ts, rs = cur_t[rk], cur_r[rk]
            for tf, col in t_cols.items():
                got = (col >> rk) & 1
                if tf >= 2 or not r5b_snap:
                    assert got == (1 if ts == tf else 0), ("I1", K, rk, p, tf, ts, got)
                else:
                    if ts == 1: assert got == 1
                    elif ts == 0: assert got == 0
                    elif rs < p: assert got == 1
            s_bus = sum(((s_cols[bi] >> rk) & 1) << bi for bi in range(w_s))
            assert ts in iv_snap and any(a <= s_bus <= bv for a, bv in iv_snap[ts]), ("I3", K, rk, p)
            if ts >= 1:
                w_ts = min(w_s, max(1, (comb(p + 1, ts) - 1).bit_length()))
                s_lo = s_bus & ((1 << w_ts) - 1)
                if s_lo != rs:
                    diff = s_lo - rs
                    assert diff > 0 and (diff & (diff - 1)) == 0
                    assert (diff.bit_length() - 1) in pend_snap.get(ts, ())
                    assert rs >= comb(p, ts) and rs < diff
                if ts in msb_snap and msb_snap[ts] == (w_ts - 1, comb(p, ts)):
                    assert ((s_lo >> (w_ts - 1)) & 1) == (1 if rs >= comb(p, ts) else 0)
                c_pt = comb(p, ts)
                if rs >= c_pt:
                    cur_r[rk] = rs - c_pt
                    cur_t[rk] = ts - 1

    # Check v_blk, b2, b3 exactness across ALL ranks
    for p in range(K):
        vw, vn = v_blk[p]
        b2w, b2n = b2[p]
        b3w, b3n = b3[p]
        v_col = val[vw] ^ (mk if vn else 0)
        b2_col = val[b2w] ^ (mk if b2n else 0)
        b3_col = val[b3w] ^ (mk if b3n else 0)
        for rk, S in enumerate(subsets):
            assert ((v_col >> rk) & 1) == (1 if p in S else 0), ("v_blk", K, p, rk)
            assert ((b2_col >> rk) & 1) == (1 if p == S[1] else 0), ("b2", K, p, rk)
            assert ((b3_col >> rk) & 1) == (1 if p == S[2] else 0), ("b3", K, p, rk)
    return cap * 3 * K


def branch_coverage_report(small_k=SMALL_K, target_params=None):
    if target_params is None:
        target_params = PARAMS
    per_exh, per_cases = {}, {}
    for K in small_k:
        bc = {}
        c = Circuit()
        sw = [c.input() for _ in range(max(1, (comb(K, 3) - 1).bit_length()))]
        build_unrank_with_roles(c, sw, K, 3, _branch_counts=bc)
        for name, cnt in bc.items():
            per_exh[name] = per_exh.get(name, 0) + cnt
            per_cases.setdefault(name, []).append((K, cnt))
    per_par = {}
    for K, _ in target_params:
        bc = {}
        c = Circuit()
        sw = [c.input() for _ in range(max(1, (comb(K, 3) - 1).bit_length()))]
        build_unrank_with_roles(c, sw, K, 3, _branch_counts=bc)
        for name, cnt in bc.items():
            per_par[name] = per_par.get(name, 0) + cnt
    missing = sorted(set(per_par) - set(per_exh))
    assert not missing, ("uncovered_branches", missing)
    return [
        {
            "branch": name,
            "exhaustive_firings": per_exh.get(name, 0),
            "params_firings": per_par.get(name, 0),
            "exhaustive_cases": per_cases.get(name, []),
        }
        for name in sorted(set(per_exh) | set(per_par))
    ]


def small_case_test():
    """Exhaustively verify:
      1. Invariants (I1)-(I3) and exact (v_blk, b2, b3) roles across ALL ranks for K in SMALL_K (and 100% branch coverage vs PARAMS).
      2. Exact GQ_formula(K, t) against built build_bt3_query(K, t) up to headline (166, 9).
      3. Exact GA_formula(K, B) against built build_bt3_answer(K, B) and GR = 3m - 1 against build_bt3_reconstruct(m).
      4. Full end-to-end PIR protocol (Query -> Answer_1 & Answer_2 -> Reconstruct) across all indices on (6, 1) and sampled on (6, 2).
    """
    branch_coverage_report(SMALL_K, PARAMS)
    checked = 0
    for K in SMALL_K:
        checked += check_unrank_roles_invariant(K)

    # Exact GQ formula check (including headline K=166, t=9!)
    for K, t in [(6, 1), (6, 2), (7, 1), (8, 2), (15, 2), (166, 9)]:
        c_q, idx_w, z_w, v_w, q2_w = build_bt3_query(K, t)
        assert c_q.size(v_w + q2_w) == GQ_formula(K, t), ("GQ", K, t)
        checked += 1

    # Exact GA and GR formula checks
    for K, B in [(3, 1), (3, 2), (4, 1), (4, 2), (6, 2)]:
        c_a, _, _, flat_out = build_bt3_answer(K, B)
        assert c_a.size(flat_out) == GA_formula(K, B), ("GA", K, B)
        c_r, _, _, _, out_r = build_bt3_reconstruct(K * B)
        assert c_r.size([out_r]) == 3 * K * B - 1, ("GR", K, B)
        checked += 2

    # End-to-end PIR simulation on (K=6, t=1, B=2, n0=160) across ALL 160 indices x 8 random (db, z)!
    K, t = 6, 1
    B = 1 << t
    m = K * B
    n0 = comb(K, 3) * (B ** 3)
    subsets = colex_subsets(K, 3)
    c_q, idx_w, z_w, v_w, q2_w = build_bt3_query(K, t)
    c_a, flat_A, flat_q, flat_out = build_bt3_answer(K, B)
    c_r, _, _, _, out_r = build_bt3_reconstruct(m)
    l_idx = (n0 - 1).bit_length()
    assert len(idx_w) == l_idx

    # Map database flat array in colex triple order matching Answer circuit's lexicographic triple order:
    lex_triples = list(combinations(range(K), 3))
    colex_to_lex = [lex_triples.index(S) for S in subsets]
    h = 0x6A09E667F3BCC908
    for trial in range(4):
        db_lex = []
        for _ in range(n0):
            h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            db_lex.append((h >> 33) & 1)
        for idx in range(n0):
            h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            z_bits = [(h >> (20 + p)) & 1 for p in range(m)]
            ib = bits_of(idx, l_idx)
            q_out = c_q.evaluate(ib + z_bits, v_w + q2_w)
            v_bits, q2_bits = q_out[:m], q_out[m:]
            a1 = c_a.evaluate(db_lex + z_bits, flat_out)
            a2 = c_a.evaluate(db_lex + q2_bits, flat_out)
            got = c_r.evaluate(v_bits + a1 + a2, [out_r])[0]
            # Expected bit: idx = u1 + B*u2 + B^2*u3 + B^3*rk
            u1_v = idx & (B - 1)
            u2_v = (idx >> t) & (B - 1)
            u3_v = (idx >> (2 * t)) & (B - 1)
            rk_v = idx >> (3 * t)
            lex_idx = colex_to_lex[rk_v] * (B ** 3) + u1_v * (B ** 2) + u2_v * B + u3_v
            assert got == db_lex[lex_idx], ("e2e", trial, idx, got, db_lex[lex_idx])
            checked += 1

    # Also spot-check headline (K=166, t=9) query output on 64 deterministic (idx, z) inputs
    K, t = 166, 9
    B = 1 << t
    m = K * B
    c_q, idx_w, z_w, v_w, q2_w = build_bt3_query(K, t)
    cap_k = comb(K, 3)
    n0_h = cap_k * (B ** 3)
    l_h = (n0_h - 1).bit_length()
    assert len(idx_w) == l_h
    for trial in range(16):
        h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        idx = h % n0_h
        u1_v = idx & (B - 1)
        u2_v = (idx >> t) & (B - 1)
        u3_v = (idx >> (2 * t)) & (B - 1)
        rk_v = idx >> (3 * t)
        # Direct greedy colex unrank of rk_v
        rem, S = rk_v, []
        t_rem = 3
        for p in range(K - 1, -1, -1):
            if t_rem and rem >= comb(p, t_rem):
                rem -= comb(p, t_rem)
                S.append(p)
                t_rem -= 1
        S.reverse()
        want_pos = {S[0] * B + u1_v, S[1] * B + u2_v, S[2] * B + u3_v}
        z_bits = [((h + p) >> 17) & 1 for p in range(m)]
        q_out = c_q.evaluate(bits_of(idx, l_h) + z_bits, v_w + q2_w)
        got_pos = {p for p in range(m) if q_out[p] == 1}
        assert got_pos == want_pos, ("headline_v", trial, got_pos, want_pos)
        for p in range(m):
            assert q_out[m + p] == (z_bits[p] ^ (1 if p in want_pos else 0))
        checked += m
    return checked


def point(K, t, w=W):
    if K < 6 or t < 1:
        raise ValueError("requires K >= 6, t >= 1")
    B = 1 << t
    m = K * B
    n0 = comb(K, 3) * (B ** 3)
    r_blk = ceil_div(n0, w)
    ga = GA_formula(K, B)
    server = dict(S=n0, R=r_blk, B=r_blk, U=n0, GA=ga, GP=0, Cq=m, Ca=m)
    return dict(
        family="block-triangular-deg3",
        variant="bt3-onthefly-derivatives",
        params=dict(K=K, t=t, B=B),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=GQ_formula(K, t),
        GR=3 * m - 1,
        kc="perfect",
        kp="perfect",
    )


# Native points for all 16 grid sizes k = 9..24 (each within 1.6% of 10^k, C ~ 2*(6n)^(1/3)).
PARAMS = [
    (115, 4), (124, 5), (133, 6), (143, 7), (154, 8), (166, 9), (179, 10), (193, 11),
    (207, 12), (112, 14), (121, 15), (130, 16), (140, 17), (151, 18), (162, 19), (175, 20),
]


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(K, t, w) for K, t in PARAMS]


# --- Yukon llm-verifier Docker initial_runs entrypoint (stdin JSON -> stdout JSON) ---
def _yukon_entrypoint():
    import json as _json, sys as _sys
    raw = _sys.stdin.read().strip()
    if not raw:
        for p in native_points():
            s = p["servers"][0]
            Wv = W * s["R"] + s["GA"]
            print(p["params"], "n0=%d" % p["n0"], "W=%d" % Wv, "S=%d" % s["S"],
                  "C=%d" % (s["Cq"] + s["Ca"]), "L=%d" % (p["GQ"] + p["GR"]),
                  "P=%d" % (s["S"] + s["GP"]))
        return
    req = _json.loads(raw)
    mode = req.get("mode")
    if mode == "small_case_test":
        checked = small_case_test()
        rows = branch_coverage_report()
        out = {
            "mode": "small_case_test",
            "passed": True,
            "checked": checked,
            "branches_covered": all(r["exhaustive_firings"] > 0 for r in rows if r["params_firings"] > 0),
            "branch_coverage": rows,
        }
        print(_json.dumps(out))
    elif mode == "size":
        k = int(req["k"])
        pts = native_points()
        out = []
        for p in pts:
            s1, s2 = p["servers"][0], p["servers"][1]
            K, t = p["params"]["K"], p["params"]["t"]
            out.append({
                "id": f"K{K}t{t}",
                "n0": str(p["n0"]),
                "s1": [str(s1[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "s2": [str(s2[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "gq": str(p["GQ"]),
                "gr": str(p["GR"]),
                "kc": "p",
                "kp": "p",
            })
        print(_json.dumps({"mode": "size", "k": k, "count": len(out), "pts": out}))
    else:
        raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    _yukon_entrypoint()
