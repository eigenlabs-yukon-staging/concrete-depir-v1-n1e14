"""Cost script: Precomputed-pair (Four-Russians b = 2) two-server CGKS PIR (rules.md rev 6.4).

Standard library only, exact integers, deterministic. Evaluates the exact cost theorem of proof.md (§5)
and lists native points for all 16 grid sizes n = 10^9 .. 10^24.

Parameters: integers g >= 2 (number of row pairs) and p >= 15 (log2 row width, c = 2^p, c_blk = 2^(p - 15)).
    n0 = 2 * g * 2^p,  m = 2 * g,  p_lo = p // 2,  p_hi = p - p_lo
    per server (both identical):
      S = 3 * g * c,  R = B = g * c_blk,  U = g * c,
      GA = 3 * g + (2 * g - 1) * c,  GP = g * c,  Cq = 2 * g,  Ca = c
    client:
      GQ = onehot_exact_gates(2 * g) + 2 * g
      GR = 3 * c + 2^(p_hi + 1) + 2^(p_lo + 1) - 7
    errors: perfect correctness, perfect privacy.
"""

W = 32768
ZERO, ONE = -1, -2


def ceil_div(a, b):
    return (a + b - 1) // b


def onehot_exact_gates(m):
    """Exact gate count of decode_onehot_msb_exact(c, x, m) (signed-literal outputs, m >= 3)."""
    b = (m - 1).bit_length()
    total = 0
    for k in range(b - 1):
        step = 1 << k
        cnt = (m - 1 + step) >> (k + 1)
        total += 2 * cnt - (1 if (cnt >= 1 and 3 * step >= m) else 0)
    return total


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

    def MUX(self, s, a, b):
        return self.XOR(a, self.AND(s, self.XOR(a, b)))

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


def decode_onehot_msb_exact(c, x, m):
    """Exact range-aware MSB-to-LSB one-hot decoder for x in [0, m), m >= 3.
    Omits (~x_k) whenever val + 2^k >= m and omits prefix guard on val == 0 when 3 * 2^k >= m.
    Returns (list of signed literals (wire, neg), lgate)."""
    assert m >= 3
    b = (m - 1).bit_length()

    def lgate(table, a, b_l, allow_neg_out=True):
        wa, na = a
        wb, nb = b_l
        if na:
            table = sum(((table >> (2 * (1 - u) + v)) & 1) << (2 * u + v) for u in (0, 1) for v in (0, 1))
        if nb:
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
    for k in range(b - 1, -1, -1):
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


def build_query(g):
    """Query circuit of proof.md §4.3: inputs row (ceil(log2(2g)) wires) and z (2g wires); outputs q2 = z XOR 1_row."""
    m = 2 * g
    b = (m - 1).bit_length()
    c = Circuit()
    row = [c.input() for _ in range(b)]
    z = [c.input() for _ in range(m)]
    v_lits, lgate = decode_onehot_msb_exact(c, row, m)
    q2 = []
    for r in range(m):
        w, neg = lgate(0b0110, (z[r], 0), v_lits[r], allow_neg_out=False)
        assert neg == 0
        q2.append(w)
    return c, row, z, q2


def build_answer_logic(g, c_len):
    """Answer circuit logic of proof.md §4.2: computes per-group (s0, s1) read offsets and masked XOR answer."""
    c = Circuit()
    q = [c.input() for _ in range(2 * g)]
    r_blk = [[c.input() for _ in range(c_len)] for _ in range(g)]
    slot_outs = []
    acc = [ZERO] * c_len
    for j in range(g):
        q0, q1 = q[2 * j], q[2 * j + 1]
        s1 = c.AND(q0, q1)
        s0 = c.gate(0b0100, q0, q1)
        act = c.OR(q0, q1)
        slot_outs.extend([s0, s1])
        for u in range(c_len):
            acc[u] = c.XOR(acc[u], c.AND(act, r_blk[j][u]))
    return c, q, r_blk, slot_outs, acc


def build_reconstruct(p):
    """Factored-chunk XOR + multiplexer reconstruction circuit of proof.md §4.4 for c = 2^p (p >= 4)."""
    assert p >= 4
    c_len = 1 << p
    p_lo = p // 2
    p_hi = p - p_lo
    q_c = 1 << p_hi
    chunk_sz = 1 << p_lo
    c = Circuit()
    a1 = [c.input() for _ in range(c_len)]
    a2 = [c.input() for _ in range(c_len)]
    col_lo = [c.input() for _ in range(p_lo)]
    col_hi = [c.input() for _ in range(p_hi)]

    d = [c.XOR(a1[u], a2[u]) for u in range(c_len)]
    # Power-of-two one-hot decoder for col_lo (p_lo >= 2): 2^(p_lo + 1) - 4 gates
    e = [
        c.gate(0b0001, col_lo[0], col_lo[1]),
        c.gate(0b0100, col_lo[0], col_lo[1]),
        c.gate(0b0010, col_lo[0], col_lo[1]),
        c.gate(0b1000, col_lo[0], col_lo[1]),
    ]
    for bit in range(2, p_lo):
        e = [c.gate(0b0100, w, col_lo[bit]) for w in e] + [c.AND(w, col_lo[bit]) for w in e]

    y = []
    for j in range(q_c):
        acc = c.AND(e[0], d[j * chunk_sz])
        for u in range(1, chunk_sz):
            acc = c.XOR(acc, c.AND(e[u], d[j * chunk_sz + u]))
        y.append([acc])
    out = build_mux_tree(c, y, col_hi)[0]
    return c, a1, a2, col_lo, col_hi, out


def GR_formula(p):
    c_len = 1 << p
    p_lo = p // 2
    p_hi = p - p_lo
    return 3 * c_len + (1 << (p_hi + 1)) + (1 << (p_lo + 1)) - 7


def small_case_test():
    """Verify exact closed-form GQ, GA, GR, index bit-width splitting, and end-to-end PIR correctness."""
    checked = 0
    # 1. Exact GQ closed form and exhaustive row-decoding correctness for g = 2..32
    for g in range(2, 33):
        m = 2 * g
        b = (m - 1).bit_length()
        cq, row_w, z_w, q2_w = build_query(g)
        assert cq.size(q2_w) == onehot_exact_gates(m) + m, ("GQ", g)
        for rv in range(m):
            rb = bits_of(rv, b)
            out = cq.evaluate(rb + [0] * m, q2_w)
            assert out == [1 if r == rv else 0 for r in range(m)]
            checked += 1

    # 2. Exact GA and GR closed forms
    for g, c_len in [(2, 1), (2, 4), (3, 4), (5, 8)]:
        ca, _, _, slot_outs, acc = build_answer_logic(g, c_len)
        assert ca.size(slot_outs + acc) == 3 * g + (2 * g - 1) * c_len, ("GA", g, c_len)
        checked += 1
    for p in (4, 5, 6, 7):
        cr, _, _, _, _, out_r = build_reconstruct(p)
        assert cr.size([out_r]) == GR_formula(p), ("GR", p)
        checked += 1

    # 3. Full end-to-end two-server PIR simulation across (g, p) in {(2, 4), (3, 4), (5, 4), (6, 5)}
    h = 0xBB67AE8584CAA73B
    for g, p in [(2, 4), (3, 4), (5, 4), (6, 5)]:
        c_len = 1 << p
        m = 2 * g
        n0 = m * c_len
        l_idx = (n0 - 1).bit_length()
        b_row = (m - 1).bit_length()
        assert l_idx == p + b_row

        cq, _, _, q2_w = build_query(g)
        ca, _, _, slot_outs, acc = build_answer_logic(g, c_len)
        cr, _, _, _, _, out_r = build_reconstruct(p)

        # Build deterministic DB and precomputed 3-slot storage per group
        db = []
        for _ in range(n0):
            h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            db.append((h >> 33) & 1)
        # Precompute slots[j][0] = row[2j+1], slots[j][1] = row[2j], slots[j][2] = row[2j] ^ row[2j+1]
        slots = []
        for j in range(g):
            r0 = db[(2 * j) * c_len : (2 * j + 1) * c_len]
            r1 = db[(2 * j + 1) * c_len : (2 * j + 2) * c_len]
            r01 = [x ^ y for x, y in zip(r0, r1)]
            slots.append([r1, r0, r01])

        def _server_ans(q_bits):
            # First get slot indices from circuit (or directly from slot_outs)
            read_vals = []
            for j in range(g):
                q0, q1 = q_bits[2 * j], q_bits[2 * j + 1]
                s0 = q0 & (1 - q1)
                s1 = q0 & q1
                sl = s0 + 2 * s1
                read_vals.extend(slots[j][sl])
            res = ca.evaluate(q_bits + read_vals, slot_outs + acc)
            # Confirm circuit's slot_outs match sl
            for j in range(g):
                q0, q1 = q_bits[2 * j], q_bits[2 * j + 1]
                assert res[2 * j] == (q0 & (1 - q1)) and res[2 * j + 1] == (q0 & q1)
            return res[2 * g :]

        for idx in range(n0):
            h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            z_bits = [(h >> (20 + r)) & 1 for r in range(m)]
            ib = bits_of(idx, l_idx)
            col_bits, row_bits = ib[:p], ib[p:]
            q2_bits = cq.evaluate(row_bits + z_bits, q2_w)
            a1 = _server_ans(z_bits)
            a2 = _server_ans(q2_bits)
            got = cr.evaluate(a1 + a2 + col_bits, [out_r])[0]
            assert got == db[idx], ("e2e", g, p, idx, got, db[idx])
            checked += 1
    return checked


def point(g, p, w=W):
    if g < 2 or p < 15:
        raise ValueError("requires integers g >= 2, p >= 15")
    c_len = 1 << p
    c_blk = c_len // w
    m = 2 * g
    n0 = m * c_len
    server = dict(
        S=3 * g * c_len,
        R=g * c_blk,
        B=g * c_blk,
        U=g * c_len,
        GA=3 * g + (2 * g - 1) * c_len,
        GP=g * c_len,
        Cq=m,
        Ca=c_len,
    )
    return dict(
        family="four-russians-cgks",
        variant="fr2-cgks-pair-precomp",
        params=dict(g=g, p=p),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=onehot_exact_gates(m) + m,
        GR=GR_formula(p),
        kc="perfect",
        kp="perfect",
    )


def _best_gp(k):
    N = 10 ** k
    best = None
    for p in range(15, 60):
        c_len = 1 << p
        g = ceil_div(N, 2 * c_len)
        if g < 2:
            continue
        comm = 2 * g + c_len
        if best is None or comm < best[0]:
            best = (comm, g, p)
    return best[1], best[2]


PARAMS = [_best_gp(k) for k in range(9, 25)]


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(g, p, w) for g, p in PARAMS]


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
        print(_json.dumps({"mode": "small_case_test", "passed": True, "checked": checked}))
    elif mode == "size":
        k = int(req["k"])
        pts = native_points()
        out = []
        for idx, p in enumerate(pts, start=9):
            s1, s2 = p["servers"][0], p["servers"][1]
            g, pv = p["params"]["g"], p["params"]["p"]
            out.append({
                "id": f"k{idx}g{g}p{pv}",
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
