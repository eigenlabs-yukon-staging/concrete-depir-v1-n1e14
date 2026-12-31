"""Cost script: Half-database full-download two-server PIR with factored-chunk reconstruction (rules.md rev 6.4).

Standard library only, exact integers, deterministic. Evaluates the exact cost theorem of proof.md (§5)
and lists native points for all 16 grid sizes n = 10^9 .. 10^24.

Parameters: integers q >= 1, d >= 2, giving n0 = q * 2^d (even) and half-size h = q * 2^(d - 1).
    per server (both identical):
      S = h,  R = B = ceil(h / w),  U = h,  GA = 0,  GP = 0,  Cq = 0,  Ca = h
    client:
      GQ = 0
      GR = (2^(d + 1) - 4) + q * (2^(d + 1) - 1) + 3 * (q - 1) = 2 * n0 + 2 * q + 2^(d + 1) - 7
    errors: perfect correctness, perfect privacy.
"""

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
    """Reference M(k, 1) tree identical to checkers/reference_circuits.py."""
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


def build_reconstruct(q, d):
    """Factored-chunk reconstruction circuit of proof.md §4.4 for n0 = q * 2^d (q >= 1, d >= 2).
    Inputs: x (n0 wires = a1 || a2), i_lo (d wires), i_hi (ceil(log2 q) wires).
    Returns (circuit, x_wires, i_lo_wires, i_hi_wires, out_wire)."""
    if q < 1 or d < 2:
        raise ValueError("requires q >= 1, d >= 2")
    n0 = q * (1 << d)
    q_bits = max(0, (q - 1).bit_length())
    c = Circuit()
    x = [c.input() for _ in range(n0)]
    i_lo = [c.input() for _ in range(d)]
    i_hi = [c.input() for _ in range(q_bits)]

    # Power-of-two one-hot decoder for i_lo (d >= 2): 2^(d + 1) - 4 gates, zero standalone NOTs.
    e = [
        c.gate(0b0001, i_lo[0], i_lo[1]),  # ~i0 & ~i1
        c.gate(0b0100, i_lo[0], i_lo[1]),  #  i0 & ~i1
        c.gate(0b0010, i_lo[0], i_lo[1]),  # ~i0 &  i1
        c.gate(0b1000, i_lo[0], i_lo[1]),  #  i0 &  i1
    ]
    for bit in range(2, d):
        nxt = [c.gate(0b0100, w, i_lo[bit]) for w in e]
        nxt += [c.AND(w, i_lo[bit]) for w in e]
        e = nxt

    chunk_sz = 1 << d
    y = []
    for j in range(q):
        acc = c.AND(e[0], x[j * chunk_sz])
        for u in range(1, chunk_sz):
            acc = c.XOR(acc, c.AND(e[u], x[j * chunk_sz + u]))
        y.append([acc])

    out = build_mux_tree(c, y, i_hi)[0] if q > 1 else y[0][0]
    return c, x, i_lo, i_hi, out


def GR_formula(q, d):
    n0 = q * (1 << d)
    return 2 * n0 + 2 * q + (1 << (d + 1)) - 7


def small_case_test():
    """Verify exact closed-form G_R, bit-width index splitting, and end-to-end PIR correctness
    across small (q, d) cases (including odd/even q, q = 1, power-of-two and non-power-of-two q)."""
    checked = 0
    cases = [(1, 2), (2, 2), (3, 2), (4, 2), (5, 2), (7, 2), (1, 3), (3, 3), (5, 3), (5, 4), (9, 3), (25, 2)]
    for q, d in cases:
        n0 = q * (1 << d)
        h = n0 // 2
        c, x_w, i_lo_w, i_hi_w, out_w = build_reconstruct(q, d)
        got = c.size([out_w])
        want = GR_formula(q, d)
        assert got == want, ("GR", q, d, got, want)
        # Verify exact bit-width split of i in [0, n0) into (i_lo, i_hi)
        l_idx = max(1, (n0 - 1).bit_length())
        assert len(i_lo_w) + len(i_hi_w) == l_idx, ("idx_width", q, d, len(i_lo_w), len(i_hi_w), l_idx)

        # Simulate full two-server protocol with partial-block storage for small block width w_sim
        for w_sim in (1, 3, 4, 8):
            r_sim = ceil_div(h, w_sim)
            h_rng = 0x243F6A8885A308D3 ^ (q << 16) ^ (d << 8) ^ w_sim
            db = []
            for _ in range(n0):
                h_rng = (h_rng * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                db.append((h_rng >> 33) & 1)
            ds1, ds2 = db[:h], db[h:]
            # Server read simulation: blocks [t*w_sim, (t+1)*w_sim), zero-extended past h (not stored/sent)
            def _ans(ds):
                bits = []
                for t in range(r_sim):
                    blk = [ds[t * w_sim + u] if (t * w_sim + u) < h else 0 for u in range(w_sim)]
                    bits.extend(blk)
                return bits[:h]
            a1, a2 = _ans(ds1), _ans(ds2)
            assert a1 + a2 == db
            for idx in range(n0):
                ib = bits_of(idx, l_idx)
                got_bit = c.evaluate(a1 + a2 + ib[:d] + ib[d:], [out_w])[0]
                assert got_bit == db[idx], ("e2e", q, d, w_sim, idx, got_bit, db[idx])
                checked += 1

        # Also check all basis databases e_pos on every idx for small n0 <= 40
        if n0 <= 40:
            for idx in range(n0):
                ib = bits_of(idx, l_idx)
                for pos in range(n0):
                    xv = [1 if u == pos else 0 for u in range(n0)]
                    got_bit = c.evaluate(xv + ib[:d] + ib[d:], [out_w])[0]
                    assert got_bit == (1 if pos == idx else 0), ("basis", q, d, idx, pos)
                    checked += 1
    return checked


def point(q, d, w=W):
    if q < 1 or d < 2:
        raise ValueError("requires integers q >= 1, d >= 2")
    n0 = q * (1 << d)
    h = n0 // 2
    r = ceil_div(h, w)
    server = dict(S=h, R=r, B=r, U=h, GA=0, GP=0, Cq=0, Ca=h)
    return dict(
        family="half-db-download",
        variant="half-db-factored-chunk-mux",
        params=dict(q=q, d=d),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=0,
        GR=GR_formula(q, d),
        kc="perfect",
        kp="perfect",
    )


# Exact native points for all 16 grid sizes n = 10^k = 5^k * 2^k (k = 9..24).
PARAMS = [(5 ** k, k) for k in range(9, 25)]


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(q, d, w) for q, d in PARAMS]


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
        for p in pts:
            s1, s2 = p["servers"][0], p["servers"][1]
            q, d = p["params"]["q"], p["params"]["d"]
            out.append({
                "id": f"n1e{d}",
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
