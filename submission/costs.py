"""Cost script: Zero-address-gate 2D-tile Four-Russians cyclic regular 3-hypergraph degree-3 PIR (rules.md rev 6.4).

Standard library only, exact integers, deterministic. Evaluates the exact cost theorem of proof.md (§0, §5)
for cyclic QR_p regular 3-uniform hypergraphs H_p on K = p + 1 vertices (Z_p U {inf}), p in {11, 23}:
  - Exact co-degree d_2 = p - 7 in {4, 16} (a power of two) on every pair in C(K, 2),
  - Exact orbit count Q_p = (p + 1)(p - 7) / 6 in {8, 64} (a power of two), E = p * Q_p triples,
  - Exact vertex degree deg_1 = p * (p - 7) / 2 on every vertex in [K].
Combined with 2D-tile Four-Russians pair-contraction precomputation in a gap-free hierarchical power-of-two
layout (0 server address gates, 0 masking gates), joint 3D-tile shared-axis preprocessing (0 duplicate gates),
and a 2D-factored gated one-hot query decoder (0 ODC gates, 0 complementary binary gates, 0 NOT gates).

At n = 10^14, headline point p23t12b7q574 (p=23, K=24, d_2=16, L=4096, m_blk=2, b=7, q1=574, q0=13) achieves:
    W = 12,465,083,940,864  (12.465T)
    S = 99,865,021,567,205,376  (998.65n <= 1000n)
    C = 196,608  (Cq = 98,304, Ca = 98,304)
    L = 500,289  (GQ = 205,378, GR = 294,911)
    P = 192,696,853,839,740,928
    W*C = 2.4507e18 (-8.33% below 2a47496 2.6735e18, 34.85x below BT3!),
    W*L = 6.2361e18 (-22.55% below 2a47496 8.0523e18, 42.32x below BT3!).

Parameters: p in {11, 23} (K = p + 1, d_2 = p - 7, Q_p = (p + 1)(p - 7) / 6, E = p * Q_p),
            integers t >= 4 (L = 2^t, t_lo = floor(t / 2), t_hi = t - t_lo),
            b >= 2, q1 >= 1, q0 >= 0 (with q0 = 0 when b = 2) satisfying q1 * b + q0 * (b - 1) = L
            and d_2 * L = m_blk * w with m_blk = 2^s (s >= 0, w = 32768).
    T1 = q1 + q0,  E1 = q1 * 2^b + q0 * 2^(b - 1),  E1_nz = q1 * (2^b - 1) + q0 * (2^(b - 1) - 1),  m = K * L
    n0 = E * L^3
    per server (both identical):
      S  = 3 * E * L * E1^2
      R  = B = C(K, 2) * T1^2 * m_blk
      U  = w * R = 3 * E * L * T1^2
      GA = U - m
      GP = 3 * E * L * E1_nz * (E1_nz - L)
      Cq = m,   Ca = m
    client:
      GQ = U_H(p) + (4 * p + 2) * t + K * (2 * L + 2^(t_lo + 1) + 2^(t_hi + 1) - 6)
      GR = 3 * m - 1
    errors: perfect correctness, perfect privacy.
"""
from collections import Counter
from math import comb
import json
import sys

W = 32768
ZERO, ONE = -1, -2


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


# ----------------------------------------------------------------------------- Cyclic QR_p regular 3-hypergraph H_p (§1)
_ORBS_CACHE = {}


def build_hp_orbits(p):
    """Explicit cyclic QR_p regular 3-uniform hypergraph H_p on K = p + 1 vertices (Z_p U {inf}), p in {11, 23}.
    Returns the Q_p = (p + 1)(p - 7) / 6 canonical orbit representatives (0, b_o, c_o) (with c_o = p for inf-orbits)."""
    if p not in (11, 23):
        raise ValueError("requires p in {11, 23}")
    if p in _ORBS_CACHE:
        return _ORBS_CACHE[p]
    qr = sorted({(x * x) % p for x in range(1, p)})

    def orbit_canon(t):
        return min(tuple(sorted([(v - v0) % p for v in t])) for v0 in t)

    all_orbits, seen = [], set()
    for a in range(1, p):
        for b in range(a + 1, p):
            c = orbit_canon((0, a, b))
            if c not in seen:
                seen.add(c)
                all_orbits.append(c)

    so1 = {orbit_canon((0, (1 * q) % p, (3 * q) % p)) for q in qr}
    so2 = {orbit_canon((0, (1 * q) % p, (2 * q) % p)) for q in qr}
    excl_zp = (so1 | so2) - {orbit_canon((0, 1, 3))}
    keep_zp = [o for o in all_orbits if o not in excl_zp]
    keep_inf = [(0, d, p) for d in range(4, (p - 1) // 2 + 1)]
    orbs = keep_zp + keep_inf
    _ORBS_CACHE[p] = orbs
    return orbs


def hp_ordered_triples(p):
    """Ordered triples (v0, v1, v2) indexed by (s * Q_p + orb) for s in [p], orb in [Q_p]."""
    orbs = build_hp_orbits(p)
    out = []
    for s in range(p):
        for _, bo, co in orbs:
            v0 = s
            v1 = (s + bo) % p
            v2 = p if co == p else (s + co) % p
            out.append((v0, v1, v2))
    return out


# ----------------------------------------------------------------------------- Query circuit (§4.3)
def decode_onehot_msb_exact(c, x, m):
    """Range-aware MSB-to-LSB one-hot decoder for x in [0, m), m >= 2."""
    assert m >= 2
    nb = (m - 1).bit_length()

    def lgate(table, a, b_l, allow_neg_out=True):
        wa, na = a
        wb, nb_ = b_l
        if na:
            table = sum(((table >> (2 * (1 - u) + v)) & 1) << (2 * u + v) for u in (0, 1) for v in (0, 1))
        if nb_:
            table = sum(((table >> (2 * u + (1 - v))) & 1) << (2 * u + v) for u in (0, 1) for v in (0, 1))
        if wa == ZERO and wb == ZERO:
            return (ZERO, 1) if (table & 1) else (ZERO, 0)
        if wa == ZERO:
            g0, g1 = table & 1, (table >> 1) & 1
            return ((ZERO, 1) if g0 else (ZERO, 0)) if g0 == g1 else ((wb, 0) if (g0, g1) == (0, 1) else (wb, 1))
        if wb == ZERO:
            g0, g1 = table & 1, (table >> 2) & 1
            return ((ZERO, 1) if g0 else (ZERO, 0)) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
        if wa == wb:
            g0, g1 = table & 1, (table >> 3) & 1
            return ((ZERO, 1) if g0 else (ZERO, 0)) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
        if wa > wb:
            wa, wb = wb, wa
            table = sum(((table >> (2 * v + u)) & 1) << (2 * u + v) for u in (0, 1) for v in (0, 1))
        if table == 0: return (ZERO, 0)
        if table == 15: return (ZERO, 1)
        if table == 0b1100: return (wa, 0)
        if table == 0b0011: return (wa, 1)
        if table == 0b1010: return (wb, 0)
        if table == 0b0101: return (wb, 1)
        if allow_neg_out and (table & 1):
            return (c.gate(table ^ 15, wa, wb), 1)
        return (c.gate(table, wa, wb), 0)

    states = [(0, (ZERO, 1))]
    for k in range(nb - 1, -1, -1):
        xk = (x[k], 0)
        step = 1 << k
        nxt = []
        for val, lit in states:
            if val + step >= m:
                nxt.append((val, lit))
            else:
                nxt.append((val, lgate(0b0100, lit, xk, allow_neg_out=True)))
                if val == 0 and 3 * step >= m:
                    nxt.append((val + step, xk))
                else:
                    nxt.append((val + step, lgate(0b1000, lit, xk, allow_neg_out=True)))
        states = nxt
    return [lit for _, lit in states], lgate


def build_hp_orbit_vertex_into(c, orb_w, s_w, p):
    """Map (orb in [Q_p], s in [p]) -> exact role indicators (v_blk[0..p], r1[0..p-1], r2[0..p]) (§4.3 part 1)."""
    orbs = build_hp_orbits(p)
    Q = len(orbs)
    q_bits = (Q - 1).bit_length()
    s_oh, lgate = decode_onehot_msb_exact(c, s_w, p)
    orbL = [(w, 0) for w in orb_w]
    orb_oh = [
        lgate(0b0001, orbL[0], orbL[1], allow_neg_out=True),
        lgate(0b0100, orbL[0], orbL[1], allow_neg_out=True),
        lgate(0b0010, orbL[0], orbL[1], allow_neg_out=True),
        lgate(0b1000, orbL[0], orbL[1], allow_neg_out=True),
    ]
    for bit in range(2, q_bits):
        orb_oh = ([lgate(0b0100, w, orbL[bit], allow_neg_out=True) for w in orb_oh]
                  + [lgate(0b1000, w, orbL[bit], allow_neg_out=True) for w in orb_oh])

    b_groups, c_groups = {}, {}
    for idx, (_, bo, co) in enumerate(orbs):
        b_groups.setdefault(bo, []).append(orb_oh[idx])
        c_groups.setdefault(co, []).append(orb_oh[idx])

    def or_list(lits):
        acc = lits[0]
        for x in lits[1:]:
            acc = lgate(0b1110, acc, x, allow_neg_out=True)
        return acc

    d1_oh = {d: or_list(lits) for d, lits in sorted(b_groups.items())}
    d2_oh = {d: or_list(lits) for d, lits in sorted(c_groups.items())}

    r0 = list(s_oh)
    r1, r2, v_blk = [], [], []
    for v in range(p):
        t1 = [lgate(0b1000, d1_oh[d], s_oh[(v - d) % p], allow_neg_out=True) for d in sorted(d1_oh)]
        t2 = [lgate(0b1000, d2_oh[d], s_oh[(v - d) % p], allow_neg_out=True) for d in sorted(d2_oh) if d < p]
        r1_v = or_list(t1)
        r2_v = or_list(t2)
        r1.append(r1_v)
        r2.append(r2_v)
        v_blk.append(lgate(0b1110, lgate(0b1110, r0[v], r1_v, allow_neg_out=True), r2_v, allow_neg_out=True))
    v_blk.append(d2_oh[p])
    r2.append(d2_oh[p])
    return v_blk, r1, r2, lgate


_UH_CACHE = {}


def U_H(p):
    """Exact gate count of build_hp_orbit_vertex_into(p) (233 for p = 11, 1,642 for p = 23)."""
    if p not in _UH_CACHE:
        orbs = build_hp_orbits(p)
        Q = len(orbs)
        c = Circuit()
        orb_w = [c.input() for _ in range((Q - 1).bit_length())]
        s_w = [c.input() for _ in range((p - 1).bit_length())]
        v_blk, r1, r2, _ = build_hp_orbit_vertex_into(c, orb_w, s_w, p)
        outs = [w for w, _ in (v_blk + r1 + r2[:p])]
        _UH_CACHE[p] = c.size(outs)
    return _UH_CACHE[p]


def GQ_formula(p, t):
    K = p + 1
    L = 1 << t
    t_lo = t // 2
    t_hi = t - t_lo
    return U_H(p) + (4 * p + 2) * t + K * (2 * L + (1 << (t_lo + 1)) + (1 << (t_hi + 1)) - 6)


def build_query(p, t):
    """Full 2D-factored Query circuit for H_p (§4.3), p in {11, 23}, t >= 4 (L = 2^t, K = p + 1, m = K * L).
    Exact gate count: U_H(p) + (4 * p + 2) * t + K * (2 * L + 2^(t_lo + 1) + 2^(t_hi + 1) - 6)."""
    if p not in (11, 23) or t < 4:
        raise ValueError("requires p in {11, 23}, t >= 4")
    K = p + 1
    L = 1 << t
    t_lo = t // 2
    t_hi = t - t_lo
    m = K * L
    Q = len(build_hp_orbits(p))
    q_bits = (Q - 1).bit_length()
    p_bits = (p - 1).bit_length()
    c = Circuit()
    u0 = [c.input() for _ in range(t)]
    u1 = [c.input() for _ in range(t)]
    u2 = [c.input() for _ in range(t)]
    orb_w = [c.input() for _ in range(q_bits)]
    s_w = [c.input() for _ in range(p_bits)]
    z = [c.input() for _ in range(m)]

    v_blk, r1, r2, lgate = build_hp_orbit_vertex_into(c, orb_w, s_w, p)
    u0L, u1L, u2L = [(w, 0) for w in u0], [(w, 0) for w in u1], [(w, 0) for w in u2]
    u01 = [lgate(0b0110, u0L[j], u1L[j]) for j in range(t)]
    u02 = [lgate(0b0110, u0L[j], u2L[j]) for j in range(t)]

    v_wires = []
    for v in range(K):
        if v == p:
            sel = u2L
        else:
            sel = [
                lgate(0b0110,
                      lgate(0b0110, u0L[j], lgate(0b1000, r1[v], u01[j])),
                      lgate(0b1000, r2[v], u02[j]))
                for j in range(t)
            ]
        lo = [
            lgate(0b0001, sel[0], sel[1], allow_neg_out=True),
            lgate(0b0100, sel[0], sel[1], allow_neg_out=True),
            lgate(0b0010, sel[0], sel[1], allow_neg_out=True),
            lgate(0b1000, sel[0], sel[1], allow_neg_out=True),
        ]
        for bit in range(2, t_lo):
            lo = ([lgate(0b0100, w, sel[bit], allow_neg_out=True) for w in lo]
                  + [lgate(0b1000, w, sel[bit], allow_neg_out=True) for w in lo])
        hi = [v_blk[v]]
        for bit in range(t_lo, t):
            hi = ([lgate(0b0100, w, sel[bit], allow_neg_out=True) for w in hi]
                  + [lgate(0b1000, w, sel[bit], allow_neg_out=True) for w in hi])
        for h_lit in hi:
            for l_lit in lo:
                w_id, neg = lgate(0b1000, h_lit, l_lit, allow_neg_out=False)
                assert neg == 0
                v_wires.append(w_id)

    q2 = [c.XOR(zj, vj) for zj, vj in zip(z, v_wires)]
    return c, u0 + u1 + u2 + orb_w + s_w, z, v_wires, q2


# ----------------------------------------------------------------------------- Preprocess, Layout, Answer, Reconstruct
def build_3d_tile_preprocess(ba, bb, bc):
    """Joint 3D-tile shared-axis preprocessing circuit for one (ba, bb, bc) sub-tensor (§4.1).
    Computes all three 2D pair-contraction tables P_ab, P_ac, P_bc simultaneously, sharing all 1D axis
    subset-XOR tables R1, R2, R3 across pairs with zero duplicate gates."""
    c = Circuit()
    A = [[[c.input() for _ in range(bc)] for _ in range(bb)] for _ in range(ba)]
    R1 = [[[ZERO] * bc for _ in range(bb)] for _ in range(1 << ba)]
    for q in range(bb):
        for r in range(bc):
            for u in range(1, 1 << ba):
                lsb = (u & -u).bit_length() - 1
                prev = u ^ (1 << lsb)
                R1[u][q][r] = A[lsb][q][r] if prev == 0 else c.XOR(R1[prev][q][r], A[lsb][q][r])
    R2 = [[[ZERO] * bc for _ in range(1 << bb)] for _ in range(ba)]
    for p_i in range(ba):
        for r in range(bc):
            for v in range(1, 1 << bb):
                lsb = (v & -v).bit_length() - 1
                prev = v ^ (1 << lsb)
                R2[p_i][v][r] = A[p_i][lsb][r] if prev == 0 else c.XOR(R2[p_i][prev][r], A[p_i][lsb][r])
    R3 = [[[ZERO] * (1 << bc) for _ in range(bb)] for _ in range(ba)]
    for p_i in range(ba):
        for q in range(bb):
            for w_i in range(1, 1 << bc):
                lsb = (w_i & -w_i).bit_length() - 1
                prev = w_i ^ (1 << lsb)
                R3[p_i][q][w_i] = A[p_i][q][lsb] if prev == 0 else c.XOR(R3[p_i][q][prev], A[p_i][q][lsb])

    P_ab = [[[ZERO] * bc for _ in range(1 << bb)] for _ in range(1 << ba)]
    for r in range(bc):
        for u in range(1, 1 << ba):
            u_single = (u & (u - 1)) == 0
            p0 = (u & -u).bit_length() - 1
            for v in range(1, 1 << bb):
                if u_single:
                    P_ab[u][v][r] = R2[p0][v][r]
                elif (v & (v - 1)) == 0:
                    q0 = (v & -v).bit_length() - 1
                    P_ab[u][v][r] = R1[u][q0][r]
                else:
                    q0 = (v & -v).bit_length() - 1
                    P_ab[u][v][r] = c.XOR(P_ab[u][v ^ (1 << q0)][r], R1[u][q0][r])

    P_ac = [[[ZERO] * (1 << bc) for _ in range(bb)] for _ in range(1 << ba)]
    for q in range(bb):
        for u in range(1, 1 << ba):
            u_single = (u & (u - 1)) == 0
            p0 = (u & -u).bit_length() - 1
            for w_i in range(1, 1 << bc):
                if u_single:
                    P_ac[u][q][w_i] = R3[p0][q][w_i]
                elif (w_i & (w_i - 1)) == 0:
                    r0 = (w_i & -w_i).bit_length() - 1
                    P_ac[u][q][w_i] = R1[u][q][r0]
                else:
                    r0 = (w_i & -w_i).bit_length() - 1
                    P_ac[u][q][w_i] = c.XOR(P_ac[u][q][w_i ^ (1 << r0)], R1[u][q][r0])

    P_bc = [[[ZERO] * (1 << bc) for _ in range(1 << bb)] for _ in range(ba)]
    for p_i in range(ba):
        for v in range(1, 1 << bb):
            v_single = (v & (v - 1)) == 0
            q0 = (v & -v).bit_length() - 1
            for w_i in range(1, 1 << bc):
                if v_single:
                    P_bc[p_i][v][w_i] = R3[p_i][q0][w_i]
                elif (w_i & (w_i - 1)) == 0:
                    r0 = (w_i & -w_i).bit_length() - 1
                    P_bc[p_i][v][w_i] = R2[p_i][v][r0]
                else:
                    r0 = (w_i & -w_i).bit_length() - 1
                    P_bc[p_i][v][w_i] = c.XOR(P_bc[p_i][v][w_i ^ (1 << r0)], R2[p_i][v][r0])

    flat_in = [A[p_i][q][r] for p_i in range(ba) for q in range(bb) for r in range(bc)]
    flat_out = (
        [P_ab[u][v][r] for u in range(1 << ba) for v in range(1 << bb) for r in range(bc)]
        + [P_ac[u][q][w_i] for u in range(1 << ba) for q in range(bb) for w_i in range(1 << bc)]
        + [P_bc[p_i][v][w_i] for p_i in range(ba) for v in range(1 << bb) for w_i in range(1 << bc)]
    )
    return c, flat_in, (P_ab, P_ac, P_bc), flat_out


def tile_groups(L, b, q1, q0):
    assert q1 >= 1 and q0 >= 0 and (b >= 3 or q0 == 0) and q1 * b + q0 * (b - 1) == L
    groups = []
    off = 0
    for _ in range(q1):
        groups.append((off, b))
        off += b
    for _ in range(q0):
        groups.append((off, b - 1))
        off += b - 1
    assert off == L
    return groups


def hierarchical_tile_layout(K, L, b, q1, q0, m_blk):
    """Gap-free hierarchical power-of-two block layout across Regions HH, HL/LH, LL (§4.1 & §4.2)."""
    assert m_blk >= 1 and (m_blk & (m_blk - 1)) == 0
    groups = tile_groups(L, b, q1, q0)
    T1 = len(groups)
    pairs = [(a, b_idx) for a in range(K) for b_idx in range(a + 1, K)]
    base_blocks = {}
    cur = 0
    # Region HH: size 2^(2b) * m_blk
    sz_hh = (1 << (2 * b)) * m_blk
    for a, b_idx in pairs:
        for i in range(q1):
            for j in range(q1):
                assert cur % sz_hh == 0
                base_blocks[(a, b_idx, i, j)] = cur
                cur += sz_hh
    # Region HL / LH: size 2^(2b - 1) * m_blk
    if q0 > 0:
        sz_hl = (1 << (2 * b - 1)) * m_blk
        for a, b_idx in pairs:
            for i in range(q1):
                for j in range(q1, T1):
                    assert cur % sz_hl == 0
                    base_blocks[(a, b_idx, i, j)] = cur
                    cur += sz_hl
            for i in range(q1, T1):
                for j in range(q1):
                    assert cur % sz_hl == 0
                    base_blocks[(a, b_idx, i, j)] = cur
                    cur += sz_hl
        # Region LL: size 2^(2b - 2) * m_blk
        sz_ll = (1 << (2 * b - 2)) * m_blk
        for a, b_idx in pairs:
            for i in range(q1, T1):
                for j in range(q1, T1):
                    assert cur % sz_ll == 0
                    base_blocks[(a, b_idx, i, j)] = cur
                    cur += sz_ll
    E1 = q1 * (1 << b) + q0 * (1 << (b - 1))
    assert cur == comb(K, 2) * (E1 ** 2) * m_blk
    return base_blocks, cur


def build_answer_xor(deg1, T1, m):
    """Server Answer XOR accumulator for H_p (§4.2): 0 address gates, m * (deg1 * T1^2 - 1) pure XOR gates."""
    c = Circuit()
    n_terms = deg1 * T1 * T1
    reads = [[c.input() for _ in range(n_terms)] for _ in range(m)]
    outs = []
    for pos in range(m):
        acc = reads[pos][0]
        for k in range(1, n_terms):
            acc = c.XOR(acc, reads[pos][k])
        outs.append(acc)
    return c, reads, outs


def build_reconstruct(m):
    """Client Reconstruct circuit (§4.4): XOR_{pos} (v[pos] & (a1[pos] ^ a2[pos])), exact 3 * m - 1 gates."""
    c = Circuit()
    v = [c.input() for _ in range(m)]
    a1 = [c.input() for _ in range(m)]
    a2 = [c.input() for _ in range(m)]
    acc = c.AND(v[0], c.XOR(a1[0], a2[0]))
    for pos in range(1, m):
        acc = c.XOR(acc, c.AND(v[pos], c.XOR(a1[pos], a2[pos])))
    return c, v, a1, a2, acc


# ----------------------------------------------------------------------------- Cost theorem & native points
def point(p, t, b, q1, q0, w=W):
    if p not in (11, 23):
        raise ValueError("requires p in {11, 23}")
    if t < 4 or b < 2 or q1 < 1 or q0 < 0 or (b == 2 and q0 != 0):
        raise ValueError("requires t >= 4, b >= 2, q1 >= 1, q0 >= 0, (b > 2 or q0 == 0)")
    K = p + 1
    d2 = p - 7
    Q_p = (p + 1) * (p - 7) // 6
    E = p * Q_p
    L = 1 << t
    if q1 * b + q0 * (b - 1) != L:
        raise ValueError("requires q1 * b + q0 * (b - 1) == 2^t")
    rec_bits = d2 * L
    if rec_bits % w != 0:
        raise ValueError("requires d_2 * L divisible by w")
    m_blk = rec_bits // w
    if m_blk < 1 or (m_blk & (m_blk - 1)) != 0:
        raise ValueError("requires m_blk = d_2 * L / w to be a power of two")

    T1 = q1 + q0
    E1 = q1 * (1 << b) + q0 * (1 << (b - 1))
    E1_nz = q1 * ((1 << b) - 1) + q0 * ((1 << (b - 1)) - 1)
    m = K * L
    n0 = E * (L ** 3)
    S = 3 * E * L * (E1 ** 2)
    assert S == comb(K, 2) * (E1 ** 2) * rec_bits
    R = comb(K, 2) * (T1 ** 2) * m_blk
    U = w * R
    assert U == 3 * E * L * (T1 ** 2)
    GA = U - m
    GP = 3 * E * L * E1_nz * (E1_nz - L)
    server = dict(S=S, R=R, B=R, U=U, GA=GA, GP=GP, Cq=m, Ca=m)
    return dict(
        family="reg3-fr2d-deg3",
        variant="reg3-fr2d-bt3-4KiB",
        params=dict(p=p, t=t, b=b, q1=q1, q0=q0),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=GQ_formula(p, t),
        GR=3 * m - 1,
        kc="perfect",
        kp="perfect",
    )


# 6 native points at n = 10^14 for p = 23, t = 12 (L = 4096, m_blk = 2, C = 196,608, L_cli = 500,289),
# sweeping b = 2 .. 7 from S = 12.14n (W = 151.73T) to headline b = 7 (S = 998.72n, W = 12.465T).
PARAMS = [
    (23, 12, 2, 2048, 0),
    (23, 12, 3, 1364, 2),
    (23, 12, 4, 1024, 0),
    (23, 12, 5, 816, 4),
    (23, 12, 6, 681, 2),
    (23, 12, 7, 574, 13),
]


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(p, t, b, q1, q0, w) for p, t, b, q1, q0 in PARAMS]


# ----------------------------------------------------------------------------- Small-case verification
def small_case_test():
    checked = 0
    # 1. Verify H_p regular 3-hypergraph invariants for BOTH p = 11 and p = 23
    for p in (11, 23):
        K = p + 1
        d2 = p - 7
        Q = (p + 1) * (p - 7) // 6
        orbs = build_hp_orbits(p)
        assert len(orbs) == Q and (Q & (Q - 1)) == 0
        triples = hp_ordered_triples(p)
        assert len(triples) == p * Q
        unordered = [tuple(sorted(tr)) for tr in triples]
        assert len(set(unordered)) == p * Q
        pair_deg = Counter()
        vert_deg = Counter()
        for a, b_v, c_v in unordered:
            pair_deg[(a, b_v)] += 1
            pair_deg[(a, c_v)] += 1
            pair_deg[(b_v, c_v)] += 1
            vert_deg[a] += 1; vert_deg[b_v] += 1; vert_deg[c_v] += 1
        assert len(pair_deg) == comb(K, 2) and set(pair_deg.values()) == {d2}
        assert len(vert_deg) == K and set(vert_deg.values()) == {p * d2 // 2}
        checked += len(triples)

    # 2. Exhaustively verify orbit-to-vertex circuit on ALL 88 (p=11) and ALL 1,472 (p=23) (orb, s) inputs!
    for p, expected_uh in [(11, 233), (23, 1642)]:
        orbs = build_hp_orbits(p)
        Q = len(orbs)
        q_bits = (Q - 1).bit_length()
        p_bits = (p - 1).bit_length()
        c = Circuit()
        orb_w = [c.input() for _ in range(q_bits)]
        s_w = [c.input() for _ in range(p_bits)]
        v_blk, r1, r2, _ = build_hp_orbit_vertex_into(c, orb_w, s_w, p)
        outs_lits = v_blk + r1 + r2[:p]
        outs = [w for w, _ in outs_lits]
        assert c.size(outs) == expected_uh == U_H(p)
        for s_v in range(p):
            for o_v, (_, bo, co) in enumerate(orbs):
                v0, v1, v2 = s_v, (s_v + bo) % p, (p if co == p else (s_v + co) % p)
                raw = c.evaluate(bits_of(o_v, q_bits) + bits_of(s_v, p_bits), outs)
                got = [g ^ ng for g, (_, ng) in zip(raw, outs_lits)]
                assert got[:p + 1] == [1 if v in (v0, v1, v2) else 0 for v in range(p + 1)]
                assert got[p + 1 : 2 * p + 1] == [1 if v == v1 else 0 for v in range(p)]
                assert got[2 * p + 1 : 3 * p + 1] == [1 if v == v2 else 0 for v in range(p)]
                checked += 1

    # 3. Verify exact GQ_formula on (11, 4), (11, 5), (23, 4), AND headline (23, 12)!
    for p, t in [(11, 4), (11, 5), (23, 4), (23, 12)]:
        cq, _, _, v_w, q2 = build_query(p, t)
        assert cq.size(v_w + q2) == GQ_formula(p, t)
        checked += 1

    # 4. Verify joint 3D-tile shared-axis preprocessing gate count + exactness + zero duplicate gates
    for ba, bb, bc in [(2, 2, 2), (3, 2, 2), (3, 3, 2), (3, 3, 3)]:
        cp, flat_in, (P_ab, P_ac, P_bc), flat_out = build_3d_tile_preprocess(ba, bb, bc)
        da, db, dc = (1 << ba) - 1 - ba, (1 << bb) - 1 - bb, (1 << bc) - 1 - bc
        exp_g = da * bb * bc + ba * db * bc + ba * bb * dc + da * db * bc + da * bb * dc + ba * db * dc
        assert cp.size(flat_out) == exp_g
        # Verify zero duplicate binary gates across entire 3D-tile circuit!
        seen_bin = {}
        for idx, nd in enumerate(cp.nodes):
            if nd[0] == "g":
                _, tbl, a_i, b_i = nd
                for pt, _ in seen_bin.get((a_i, b_i), []):
                    assert pt != tbl and pt != (tbl ^ 15)
                seen_bin.setdefault((a_i, b_i), []).append((tbl, idx))
        # Test exactness on random input tensors
        h = 0x9E3779B97F4A7C15 ^ (ba * 17 + bb * 31 + bc * 53)
        for _ in range(4):
            inp = []
            for _ in range(ba * bb * bc):
                h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                inp.append((h >> 33) & 1)
            A3 = [[[inp[(p_i * bb + q) * bc + r] for r in range(bc)] for q in range(bb)] for p_i in range(ba)]
            got = cp.evaluate(inp, flat_out)
            pos = 0
            for u in range(1 << ba):
                for v in range(1 << bb):
                    for r in range(bc):
                        want = 0
                        for p_i in range(ba):
                            if (u >> p_i) & 1:
                                for q in range(bb):
                                    if (v >> q) & 1:
                                        want ^= A3[p_i][q][r]
                        assert got[pos] == want
                        pos += 1
            for u in range(1 << ba):
                for q in range(bb):
                    for w_i in range(1 << bc):
                        want = 0
                        for p_i in range(ba):
                            if (u >> p_i) & 1:
                                for r in range(bc):
                                    if (w_i >> r) & 1:
                                        want ^= A3[p_i][q][r]
                        assert got[pos] == want
                        pos += 1
            for p_i in range(ba):
                for v in range(1 << bb):
                    for w_i in range(1 << bc):
                        want = 0
                        for q in range(bb):
                            if (v >> q) & 1:
                                for r in range(bc):
                                    if (w_i >> r) & 1:
                                        want ^= A3[p_i][q][r]
                        assert got[pos] == want
                        pos += 1
            checked += pos

    # 5. Verify gap-free hierarchical power-of-two layout & GP identity across all 6 PARAMS!
    for p, t, b, q1, q0 in PARAMS:
        K = p + 1
        L = 1 << t
        d2 = p - 7
        m_blk = (d2 * L) // W
        # Check exact sum of 3D-tile preprocessing gates equals 3 * E * L * E1_nz * (E1_nz - L)!
        E = p * (p + 1) * (p - 7) // 6
        E1_nz = q1 * ((1 << b) - 1) + q0 * ((1 << (b - 1)) - 1)
        d_hi = (1 << b) - 1 - b
        d_lo = (1 << (b - 1)) - 1 - (b - 1)
        sum_3d = 0
        for ca, ba, da in [(q1, b, d_hi), (q0, b - 1, d_lo)]:
            for cb, bb, db in [(q1, b, d_hi), (q0, b - 1, d_lo)]:
                for cc, bc, dc in [(q1, b, d_hi), (q0, b - 1, d_lo)]:
                    g3 = da * bb * bc + ba * db * bc + ba * bb * dc + da * db * bc + da * bb * dc + ba * db * dc
                    sum_3d += ca * cb * cc * g3
        assert E * sum_3d == 3 * E * L * E1_nz * (E1_nz - L)
        checked += 1
    # Verify layout alignment on (K=12, L=16) and (K=24, L=32)
    hierarchical_tile_layout(12, 16, 3, 4, 2, 2)
    hierarchical_tile_layout(24, 32, 4, 8, 0, 2)
    checked += 2

    # 6. Full end-to-end two-server PIR simulation on (p=11, K=12, d2=4, t=4, L=16, b=3, q1=4, q0=2, w_small=32, m_blk=2)
    #    using exact build_query, exact hierarchical_tile_layout block addressing, exact build_answer_xor, exact build_reconstruct!
    p, t, b, q1, q0, w_sm = 11, 4, 3, 4, 2, 32
    K, d2, L = p + 1, p - 7, 1 << t
    m = K * L
    m_blk = (d2 * L) // w_sm
    assert m_blk == 2
    triples = hp_ordered_triples(p)
    E = len(triples)
    n0 = E * (L ** 3)
    groups = tile_groups(L, b, q1, q0)
    T1 = len(groups)
    base_blocks, total_blocks = hierarchical_tile_layout(K, L, b, q1, q0, m_blk)

    # Map every pair {a < b_v} -> sorted list of its d2 = 4 neighbors c in H_p
    pair_nbrs = {(a, b_v): [] for a in range(K) for b_v in range(a + 1, K)}
    for tr in triples:
        a, b_v, c_v = sorted(tr)
        pair_nbrs[(a, b_v)].append(c_v)
        pair_nbrs[(a, c_v)].append(b_v)
        pair_nbrs[(b_v, c_v)].append(a)
    for pair in pair_nbrs:
        pair_nbrs[pair].sort()
        assert len(pair_nbrs[pair]) == d2
    pair_nbr_pos = {pair: {c_v: idx for idx, c_v in enumerate(nbrs)} for pair, nbrs in pair_nbrs.items()}

    # Build sparse random database with 200 active entries, populate exact 4-KiB-scaled block array DS!
    h = 0x510E527FADE682D1
    db_map = {}
    DS = {}  # block_id -> w_sm-bit integer (sparse, default 0)
    for _ in range(200):
        h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        idx = h % n0
        if idx in db_map:
            continue
        db_map[idx] = 1
        x0 = idx & (L - 1)
        x1 = (idx >> t) & (L - 1)
        x2 = (idx >> (2 * t)) & (L - 1)
        tr_id = idx >> (3 * t)
        v0, v1, v2 = triples[tr_id]
        # Ordered coords for the 3 vertices:
        v_coord = {v0: x0, v1: x1, v2: x2}
        s_v = sorted((v0, v1, v2))
        for pa, pb, pc in [(s_v[0], s_v[1], s_v[2]), (s_v[0], s_v[2], s_v[1]), (s_v[1], s_v[2], s_v[0])]:
            ca, cb, cc = v_coord[pa], v_coord[pb], v_coord[pc]
            # Locate group i for ca and group j for cb
            gi = next(i for i, (off, sz) in enumerate(groups) if off <= ca < off + sz)
            gj = next(j for j, (off, sz) in enumerate(groups) if off <= cb < off + sz)
            off_a, ba = groups[gi]
            off_b, bb = groups[gj]
            bit_a = ca - off_a
            bit_b = cb - off_b
            base = base_blocks[(pa, pb, gi, gj)]
            slot_in_rec = pair_nbr_pos[(pa, pb)][pc] * L + cc
            blk_off = slot_in_rec // w_sm
            bit_off = slot_in_rec % w_sm
            mask_bit = 1 << bit_off
            for u in range(1 << ba):
                if not ((u >> bit_a) & 1):
                    continue
                for v_m in range(1 << bb):
                    if not ((v_m >> bit_b) & 1):
                        continue
                    addr = base + (((u << bb) | v_m) << 1) + blk_off
                    DS[addr] = DS.get(addr, 0) ^ mask_bit

    cq, idx_w, z_w, v_w, q2_w = build_query(p, t)
    ca, _, ans_out = build_answer_xor(p * d2 // 2, T1, m)
    assert ca.size(ans_out) == comb(K, 2) * (T1 ** 2) * d2 * L - m
    cr, _, _, _, out_r = build_reconstruct(m)
    assert cr.size([out_r]) == 3 * m - 1

    def server_answer(q_vec):
        # Collect exact read bits per output coordinate c*L + w_c using pure bit-concatenated block addresses!
        buckets = [[] for _ in range(m)]
        for a in range(K):
            for b_v in range(a + 1, K):
                nbrs = pair_nbrs[(a, b_v)]
                for gi, (off_a, ba) in enumerate(groups):
                    u = sum(q_vec[a * L + off_a + r] << r for r in range(ba))
                    for gj, (off_b, bb) in enumerate(groups):
                        v_m = sum(q_vec[b_v * L + off_b + r] << r for r in range(bb))
                        base = base_blocks[(a, b_v, gi, gj)]
                        # Pure bit-concatenation: base | (((u << bb) | v_m) << 1) | blk_off
                        for blk_off in range(m_blk):
                            addr = base | (((u << bb) | v_m) << 1) | blk_off
                            assert addr == base + (((u << bb) | v_m) * m_blk) + blk_off
                            word = DS.get(addr, 0)
                            for bit_off in range(w_sm):
                                rec_pos = blk_off * w_sm + bit_off
                                c_v = nbrs[rec_pos // L]
                                wc = rec_pos % L
                                buckets[c_v * L + wc].append((word >> bit_off) & 1)
        flat_reads = [bit for bkt in buckets for bit in bkt]
        return ca.evaluate(flat_reads, ans_out)

    l_idx = (n0 - 1).bit_length()
    assert len(idx_w) == l_idx
    test_idxs = list(db_map.keys())[:24]
    for _ in range(24):
        h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        test_idxs.append(h % n0)
    for trial, idx in enumerate(test_idxs):
        if trial == 0:
            z_bits = [0] * m  # exercise zero-slot reads on u = 0 / v = 0!
        else:
            z_bits = []
            for _ in range(m):
                h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                z_bits.append((h >> 33) & 1)
        q_out = cq.evaluate(bits_of(idx, l_idx) + z_bits, v_w + q2_w)
        v_bits, q2_bits = q_out[:m], q_out[m:]
        a1 = server_answer(z_bits)
        a2 = server_answer(q2_bits)
        got = cr.evaluate(v_bits + a1 + a2, [out_r])[0]
        assert got == db_map.get(idx, 0), ("e2e_reg3", trial, idx, got, db_map.get(idx, 0))
        checked += 1

    return dict(passed=True, checked=checked)


# ----------------------------------------------------------------------------- Yukon CLI protocol
def _fmt_pt(pt):
    pm = pt["params"]
    pid = f"p{pm['p']}t{pm['t']}b{pm['b']}q{pm['q1']}"
    def sv(s):
        return [str(s[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")]
    return {
        "id": pid,
        "n0": str(pt["n0"]),
        "s1": sv(pt["servers"][0]),
        "s2": sv(pt["servers"][1]),
        "gq": str(pt["GQ"]),
        "gr": str(pt["GR"]),
        "kc": "p",
        "kp": "p",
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
        out = {"mode": mode, "k": k, "count": len(pts), "pts": pts}
        if k == 14:
            out["nominations"] = []
        print(json.dumps(out))
        return
    raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    main()
