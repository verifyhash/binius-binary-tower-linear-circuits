#!/usr/bin/env python3
"""Standalone exact verifier for Binius binary-tower linear XOR SLP circuits."""
import pathlib
import random
import sys

BASE = pathlib.Path(__file__).resolve().parent


def tower_mul_xk(k: int, a: int) -> int:
    if k <= 0:
        return a & 1
    half = 1 << (k - 1)
    mask = (1 << half) - 1
    a0, a1 = a & mask, (a >> half) & mask
    return a1 | ((a0 ^ tower_mul_xk(k - 1, a1)) << half)


def tower_sq(k: int, a: int) -> int:
    if k <= 0:
        return a & 1
    half = 1 << (k - 1)
    mask = (1 << half) - 1
    s0 = tower_sq(k - 1, a & mask)
    s1 = tower_sq(k - 1, (a >> half) & mask)
    return (s0 ^ s1) | (tower_mul_xk(k - 1, s1) << half)


def tower_mul(k: int, a: int, b: int) -> int:
    if k <= 0:
        return (a & b) & 1
    if a == 0 or b == 0:
        return 0
    half = 1 << (k - 1)
    mask = (1 << half) - 1
    a0, a1 = a & mask, (a >> half) & mask
    b0, b1 = b & mask, (b >> half) & mask
    p0 = tower_mul(k - 1, a0, b0)
    p1 = tower_mul(k - 1, a1, b1)
    p2 = tower_mul(k - 1, a0 ^ a1, b0 ^ b1)
    lo = p0 ^ p1
    hi = p2 ^ lo ^ tower_mul_xk(k - 1, p1)
    return lo | (hi << half)


def ghash_mul(a: int, b: int) -> int:
    red = 0x87
    mask = (1 << 128) - 1
    res = 0
    aa, bb = a, b
    while bb:
        if bb & 1:
            res ^= aa
        bb >>= 1
        hi = (aa >> 127) & 1
        aa = ((aa << 1) & mask) ^ (red if hi else 0)
    return res


def ghash_inv(a: int) -> int:
    res = 1
    cur = ghash_mul(a, a)
    for _ in range(127):
        res = ghash_mul(res, cur)
        cur = ghash_mul(cur, cur)
    return res


def build_sq_t7() -> list[int]:
    M = [0] * 128
    for c in range(128):
        y = tower_sq(7, 1 << c)
        for r in range(128):
            if (y >> r) & 1:
                M[r] |= 1 << c
    return M


def build_subspace_w6_t6() -> list[int]:
    k, n, si = 6, 64, 6
    betas = [1 << j for j in range(si)]
    cs = []
    for m in range(si):
        cm = betas[m]
        cs.append(cm)
        for j in range(m + 1, si):
            bj = betas[j]
            betas[j] = tower_sq(k, bj) ^ tower_mul(k, cm, bj)
    M = [0] * n
    for c in range(n):
        cur = 1 << c
        for cm in cs:
            cur = tower_sq(k, cur) ^ tower_mul(k, cm, cur)
        for r in range(n):
            if (cur >> r) & 1:
                M[r] |= 1 << c
    return M


def build_iso_t7_ghash() -> list[int]:
    n, k = 128, 7
    base_rows = [0] * n
    for j in range(n):
        col = ghash_mul(1 << j, 1 << j) ^ (1 << j)
        for r in range(n):
            if (col >> r) & 1:
                base_rows[r] |= 1 << j

    def solve_as(rhs: int) -> int:
        rows = list(base_rows)
        rb = [(rhs >> r) & 1 for r in range(n)]
        piv_row = [-1] * n
        cur_r = 0
        for j in range(1, n):
            piv = next(r for r in range(cur_r, n) if (rows[r] >> j) & 1)
            rows[cur_r], rows[piv] = rows[piv], rows[cur_r]
            rb[cur_r], rb[piv] = rb[piv], rb[cur_r]
            for r in range(n):
                if r != cur_r and ((rows[r] >> j) & 1):
                    rows[r] ^= rows[cur_r]
                    rb[r] ^= rb[cur_r]
            piv_row[j] = cur_r
            cur_r += 1
        y = 0
        for j in range(1, n):
            if rb[piv_row[j]]:
                y |= 1 << j
        return y

    xs = [1]
    for _ in range(k):
        xm1 = xs[-1]
        yj = solve_as(ghash_inv(ghash_mul(xm1, xm1)))
        xj = ghash_mul(xm1, yj)
        assert (ghash_mul(xj, xj) ^ ghash_mul(xm1, xj) ^ 1) == 0
        xs.append(xj)
    cols = [1]
    for r in range(k):
        xr = xs[r + 1]
        cols.extend(ghash_mul(c, xr) for c in list(cols))
    M = [0] * n
    for c, v in enumerate(cols):
        for r in range(n):
            if (v >> r) & 1:
                M[r] |= 1 << c
    return M


def apply_mat(M: list[int], x: int) -> int:
    y = 0
    for r, row in enumerate(M):
        if (row & x).bit_count() & 1:
            y |= 1 << r
    return y


def verify_slp(path: pathlib.Path, n: int, expected_rows: list[int], exp_gates: int, exp_depth: int) -> None:
    vals = {f"x{i}": (1 << i) for i in range(n)}
    depths = {f"x{i}": 0 for i in range(n)}
    outs = {}
    gates = 0
    for ln in path.read_text(encoding="utf-8").splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        lhs, rhs = [p.strip() for p in s.split("=", 1)]
        assert lhs not in vals or lhs.startswith("y"), f"redefined wire {lhs}"
        if "^" in rhs:
            a, b = [p.strip() for p in rhs.split("^", 1)]
            assert a in vals and b in vals, f"undefined wire in {s}"
            vals[lhs] = vals[a] ^ vals[b]
            depths[lhs] = max(depths[a], depths[b]) + 1
            gates += 1
        else:
            assert rhs in vals, f"undefined wire in {s}"
            vals[lhs] = vals[rhs]
            depths[lhs] = depths[rhs]
        if lhs.startswith("y"):
            outs[int(lhs[1:])] = (vals[lhs], depths[lhs])
    assert len(outs) == n
    max_d = max(outs[i][1] for i in range(n))
    got_rows = [outs[i][0] for i in range(n)]
    assert got_rows == expected_rows, f"Matrix mismatch in {path.name}"
    assert gates == exp_gates, f"Gate count mismatch in {path.name}: {gates} != {exp_gates}"
    assert max_d == exp_depth, f"Depth mismatch in {path.name}: {max_d} != {exp_depth}"
    print(f"[PASS] {path.name}: {n}x{n}, {gates} XOR gates, depth {max_d} (exact matrix match)")


def main() -> int:
    iso = build_iso_t7_ghash()
    verify_slp(BASE / "circuits/binius_t7_to_ghash_2854_d7.slp", 128, iso, 2854, 7)
    # Extra field-homomorphism check on random T_7 pairs
    rng = random.Random(20261211)
    for _ in range(64):
        a = rng.getrandbits(128)
        b = rng.getrandbits(128)
        assert apply_mat(iso, tower_mul(7, a, b)) == ghash_mul(apply_mat(iso, a), apply_mat(iso, b))
    print("[PASS] T_7 -> GHASH field homomorphism verified on 64 random 128-bit pairs")

    verify_slp(BASE / "circuits/binius_sq_t7_493_d7.slp", 128, build_sq_t7(), 493, 7)
    w6 = build_subspace_w6_t6()
    verify_slp(BASE / "circuits/binius_subspace_w6_t6_472_d8.slp", 64, w6, 472, 8)
    verify_slp(BASE / "circuits/binius_subspace_w6_t6_473_d7.slp", 64, w6, 473, 7)
    print("[ALL PASS] 4/4 Binius binary-tower linear XOR circuits verified!")
    return 0


if __name__ == "__main__":
    sys.exit(main())
