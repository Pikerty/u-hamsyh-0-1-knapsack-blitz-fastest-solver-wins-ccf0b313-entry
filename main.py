"""Exact 0/1 knapsack solver (Python 3.13, standard library only).

Reads a batch of cases from /input/<id>.in and writes one answer per
case to /output/<id>.out. Input: first integer T, then per case N W
followed by N pairs (weight, value). Each answer is the maximum total
value of a subset whose total weight is at most W.

Per case the solver estimates the cost of each exact method and runs
the cheapest:
  * every usable item fits -> sum of values
  * meet in the middle (both halves pruned to their Pareto frontier)
  * DP over capacities (exact-weight states, reachable-weight limit)
  * DP over values (minimum weight per value)
  * grouped DP when many items share a weight (or a value): taking k
    items of one weight is worth the k largest values of that weight,
    so one pass per distinct weight replaces one pass per item
  * branch and bound (ratio order, fractional-knapsack bound) as a
    budgeted front end for large DP cases, falling back to DP when
    the node budget runs out
Weights (values) are scaled by their gcd before a capacity (value) DP.
"""

import os
import sys
from bisect import bisect_right
from math import gcd

NEG = -4000000000000000000  # unreachable capacity state; drift stays << 0
INF = 4000000000000000000   # unreachable value state; real weights << INF


def cap_dp(items, W):
    """items sorted by weight ascending. dp[c] = best value at weight c."""
    dp = [NEG] * (W + 1)
    dp[0] = 0
    cur = 0
    if W >= 6000:
        for w, v in items:
            hi = cur + w
            if hi > W:
                hi = W
            seg = dp[:hi + 1 - w]
            dp[w:hi + 1] = [a if a >= b else b
                            for a, b in zip(dp[w:hi + 1], [x + v for x in seg])]
            cur = hi
    else:
        for w, v in items:
            hi = cur + w
            if hi > W:
                hi = W
            for c in range(hi, w - 1, -1):
                cand = dp[c - w] + v
                if cand > dp[c]:
                    dp[c] = cand
            cur = hi
    return max(dp)


def cap_grouped(items, W):
    """items sorted by (weight, value). One bounded pass per weight."""
    dp = [NEG] * (W + 1)
    dp[0] = 0
    n = len(items)
    i = 0
    while i < n:
        w = items[i][0]
        j = i + 1
        while j < n and items[j][0] == w:
            j += 1
        # values of this weight, largest first (run is ascending)
        pref = [0]
        s = 0
        for k in range(j - 1, i - 1, -1):
            s += items[k][1]
            pref.append(s)
        cnt = j - i
        kmax = W // w
        if kmax > cnt:
            kmax = cnt
        ndp = dp[:]
        for k in range(1, kmax + 1):
            kw = k * w
            pk = pref[k]
            seg = dp[:W + 1 - kw]
            ndp[kw:] = [a if a >= b else b
                        for a, b in zip(ndp[kw:], [x + pk for x in seg])]
        dp = ndp
        i = j
    return max(dp)


def val_dp(items, W, total_v):
    """items sorted by value ascending. dp[t] = min weight for value t."""
    dp = [INF] * (total_v + 1)
    dp[0] = 0
    cur = 0
    if total_v >= 6000:
        for w, v in items:
            hi = cur + v
            seg = dp[:hi + 1 - v]
            dp[v:hi + 1] = [a if a <= b else b
                            for a, b in zip(dp[v:hi + 1], [x + w for x in seg])]
            cur = hi
    else:
        for w, v in items:
            hi = cur + v
            for t in range(hi, v - 1, -1):
                cand = dp[t - v] + w
                if cand < dp[t]:
                    dp[t] = cand
            cur = hi
    for t in range(total_v, -1, -1):
        if dp[t] <= W:
            return t
    return 0


def val_grouped(items, W, total_v):
    """items sorted by (value, weight). One bounded pass per value."""
    dp = [INF] * (total_v + 1)
    dp[0] = 0
    n = len(items)
    i = 0
    while i < n:
        v0 = items[i][1]
        j = i + 1
        while j < n and items[j][1] == v0:
            j += 1
        # weights of this value, smallest first (run is ascending)
        pref = [0]
        s = 0
        for k in range(i, j):
            s += items[k][0]
            pref.append(s)
        cnt = j - i
        kmax = total_v // v0
        if kmax > cnt:
            kmax = cnt
        ndp = dp[:]
        for k in range(1, kmax + 1):
            kv = k * v0
            pk = pref[k]
            seg = dp[:total_v + 1 - kv]
            ndp[kv:] = [a if a <= b else b
                        for a, b in zip(ndp[kv:], [x + pk for x in seg])]
        dp = ndp
        i = j
    for t in range(total_v, -1, -1):
        if dp[t] <= W:
            return t
    return 0


def mitm(items, W):
    n = len(items)
    half = n // 2

    def frontier(part):
        pairs = [(0, 0)]
        for w, v in part:
            pairs += [(pw + w, pv + v) for pw, pv in pairs if pw + w <= W]
        pairs.sort()
        bw = []
        bv = []
        best = -1
        for w, v in pairs:
            if v > best:
                bw.append(w)
                bv.append(v)
                best = v
        return bw, bv

    bw, bv = frontier(items[half:])
    aw, av = frontier(items[:half])
    ans = 0
    for w, v in zip(aw, av):
        cand = v + bv[bisect_right(bw, W - w) - 1]
        if cand > ans:
            ans = cand
    return ans


def branch_and_bound(items, W, budget):
    """Exact DFS in value/weight order with a fractional bound.

    Returns the optimum, or None when the node budget is exhausted.
    Items are ordered by float ratio; float rounding can only swap
    ratios within one ulp, which moves the fractional optimum by far
    less than 1 in total (bounded by 2^-52 * total value), so the
    integer bound floor(fractional) + 1 stays a valid upper bound.
    """
    it = sorted(items, key=lambda p: p[1] / p[0], reverse=True)
    n = len(it)
    ws = [p[0] for p in it]
    vs = [p[1] for p in it]
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    for i in range(n):
        pw[i + 1] = pw[i] + ws[i]
        pv[i + 1] = pv[i] + vs[i]

    # Lower bounds: ratio greedy, best single item, and the greedy
    # solution repaired to include the fractional break item.
    best = 0
    cap = W
    taken = []
    for i in range(n):
        if ws[i] <= cap:
            cap -= ws[i]
            best += vs[i]
            taken.append(i)
    for v in vs:
        if v > best:
            best = v
    b = bisect_right(pw, W, 0, n + 1) - 1
    if b < n and ws[b] <= W:
        cap2 = W - ws[b]
        val2 = vs[b]
        for i in range(n):
            if i != b and ws[i] <= cap2:
                cap2 -= ws[i]
                val2 += vs[i]
        if val2 > best:
            best = val2

    nodes = 0
    stack = [(0, W, 0)]
    push = stack.append
    pop = stack.pop
    while stack:
        i, cap, val = pop()
        nodes += 1
        if nodes > budget:
            return None
        if val > best:
            best = val
        if i >= n:
            continue
        if pw[n] - pw[i] <= cap:
            cand = val + pv[n] - pv[i]
            if cand > best:
                best = cand
            continue
        if val + pv[n] - pv[i] <= best:
            continue
        j = bisect_right(pw, pw[i] + cap, i, n + 1) - 1
        ub = val + pv[j] - pv[i] + (cap - (pw[j] - pw[i])) * vs[j] // ws[j] + 1
        if ub <= best:
            continue
        push((i + 1, cap, val))
        if ws[i] <= cap:
            push((i + 1, cap - ws[i], val + vs[i]))
    return best


def solve_case(items, W):
    base = 0
    usable = []
    sum_w = 0
    sum_v = 0
    gw = 0
    gv = 0
    for w, v in items:
        if v <= 0:
            continue
        if w <= 0:
            base += v
            continue
        if w > W:
            continue
        usable.append((w, v))
        sum_w += w
        sum_v += v
        gw = gcd(gw, w)
        gv = gcd(gv, v)
    if not usable:
        return base
    if sum_w <= W:
        return base + sum_v
    n = len(usable)

    # Scaled dimensions for the two DPs.
    Wc = W // gw if gw > 1 else W
    sum_vc = sum_v // gv if gv > 1 else sum_v

    cap_est = n * Wc * 0.7
    val_est = n * sum_vc * 0.5
    mitm_est = (1 << (n // 2)) * 3.0 if n <= 38 else float("inf")

    by_w = None
    by_v = None
    gcap_est = float("inf")
    gval_est = float("inf")
    distinct_w = len({w for w, v in usable})
    if distinct_w * 2 < n:
        by_w = sorted(usable)
        est = 0
        i = 0
        while i < n:
            w = by_w[i][0]
            j = i + 1
            while j < n and by_w[j][0] == w:
                j += 1
            kmax = Wc // (w // gw if gw > 1 else w)
            if kmax > j - i:
                kmax = j - i
            est += kmax * Wc * 0.65
            i = j
        gcap_est = est
    distinct_v = len({v for w, v in usable})
    if distinct_v * 2 < n:
        by_v = sorted(usable, key=lambda p: (p[1], p[0]))
        est = 0
        i = 0
        while i < n:
            v0 = by_v[i][1]
            j = i + 1
            while j < n and by_v[j][1] == v0:
                j += 1
            kmax = sum_vc // (v0 // gv if gv > 1 else v0)
            if kmax > j - i:
                kmax = j - i
            est += kmax * sum_vc * 0.65
            i = j
        gval_est = est

    best_est = cap_est
    method = 0  # 0 cap, 1 val, 2 mitm, 3 grouped cap, 4 grouped val
    if val_est < best_est:
        best_est = val_est
        method = 1
    if mitm_est < best_est:
        best_est = mitm_est
        method = 2
    if gcap_est < best_est:
        best_est = gcap_est
        method = 3
    if gval_est < best_est:
        best_est = gval_est
        method = 4

    if best_est > 15000 and n >= 25:
        budget = int(best_est // 50)
        if budget < 3000:
            budget = 3000
        elif budget > 500000:
            budget = 500000
        ans = branch_and_bound(usable, W, budget)
        if ans is not None:
            return base + ans

    if method == 2:
        return base + mitm(usable, W)
    if method == 0:
        if by_w is None:
            by_w = sorted(usable)
        if gw > 1:
            by_w = [(w // gw, v) for w, v in by_w]
        return base + cap_dp(by_w, Wc)
    if method == 3:
        if gw > 1:
            by_w = [(w // gw, v) for w, v in by_w]
        return base + cap_grouped(by_w, Wc)
    if method == 1:
        if by_v is None:
            by_v = sorted(usable, key=lambda p: (p[1], p[0]))
        if gv > 1:
            by_v = [(w, v // gv) for w, v in by_v]
            return base + val_dp(by_v, W, sum_vc) * gv
        return base + val_dp(by_v, W, sum_vc)
    # method == 4
    if gv > 1:
        by_v = [(w, v // gv) for w, v in by_v]
        return base + val_grouped(by_v, W, sum_vc) * gv
    return base + val_grouped(by_v, W, sum_vc)


def solve_bytes(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        n = nums[idx]
        W = nums[idx + 1]
        idx += 2
        items = [(nums[idx + 2 * k], nums[idx + 2 * k + 1]) for k in range(n)]
        idx += 2 * n
        out.append(str(solve_case(items, W)))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = []
    if os.path.isdir(in_dir):
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
            stem = name[:-3]
            with open(os.path.join(out_dir, stem + ".out"), "wb") as fh:
                fh.write(solve_bytes(data))
    else:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.buffer.write(solve_bytes(data))


if __name__ == "__main__":
    main()
