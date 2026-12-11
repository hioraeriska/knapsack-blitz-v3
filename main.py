# schedule: dev ends 2026-12-11T22:00Z, final heat net-null cpu_us, paid Top 3
# Exact 0/1 knapsack, dispatched per case shape:
#   all-fit / tiny SWAR / grouped small-capacity SWAR / capacity SWAR /
#   Dantzig core branch-and-bound with reduced-cost fixing /
#   sort-merge Pareto meet-in-the-middle / value SWAR fallback.
import os
from bisect import bisect_right
from itertools import accumulate
from operator import itemgetter

_first = itemgetter(0)
_second = itemgetter(1)

_pat = {}


def _pattern(lanes, f):
    key = (lanes, f)
    got = _pat.get(key)
    if got is None:
        ones = ((1 << (lanes * f)) - 1) // ((1 << f) - 1)
        guard = ones << (f - 1)
        got = (ones, guard, (1 << (f - 1)) - 1, {})
        _pat[key] = got
    return got


def swar_cap(items, cap, ub):
    # Lane c holds the best value with total weight <= c.  The guard bit
    # at the top of each lane makes the lane-wise maximum a few bigint ops.
    f = ub.bit_length() + 1
    ones, guard, low, shifted = _pattern(cap + 1, f)
    dp = 0
    for w, v in items:
        s = w * f
        sh = shifted.get(w)
        if sh is None:
            sh = ones << s
            shifted[w] = sh
        cand = (dp << s) + v * sh
        diff = (dp | guard) - cand
        dp = cand + (diff & (((diff & guard) >> (f - 1)) * low))
    return (dp >> (cap * f)) & ((1 << f) - 1)


def swar_val(items, cap, total_v):
    # Lane x holds G + remaining capacity + 1 for the lightest way to
    # reach value x, or G when unreachable; G exceeds every weight, so
    # subtracting a weight never borrows across lanes.
    g = max(w for w, v in items) + 1
    ub = g + cap + 1
    f = ub.bit_length() + 1
    ones, guard, low, shifted = _pattern(total_v + 1, f)
    dp = g * ones + cap + 1
    for w, v in items:
        sh = shifted.get(v)
        if sh is None:
            sh = ones << (v * f)
            shifted[v] = sh
        cand = (dp << (v * f)) - w * sh
        diff = (dp | guard) - cand
        dp = cand + (diff & (((diff & guard) >> (f - 1)) * low))
    reach = ((dp | guard) - (g + 1) * ones) & guard
    return (reach.bit_length() - 1) // f


def bnb(items, cap, node_cap):
    # Ratio order, LP break item, greedy incumbent, exact reduced-cost
    # fixing, then branch-and-bound on the unfixed core with the Dantzig
    # bound.  Returns None when the node cap is exceeded.
    dec = sorted(((v / w, w, v) for w, v in items), reverse=True)
    ws = [d[1] for d in dec]
    vs = [d[2] for d in dec]
    for i in range(len(ws) - 1):
        if vs[i] * ws[i + 1] < vs[i + 1] * ws[i]:
            from fractions import Fraction
            order = sorted(range(len(ws)),
                           key=lambda i: Fraction(vs[i], ws[i]),
                           reverse=True)
            ws = [ws[i] for i in order]
            vs = [vs[i] for i in order]
            break
    pw = [0] + list(accumulate(ws))
    pv = [0] + list(accumulate(vs))
    k = bisect_right(pw, cap) - 1
    if k == len(ws):
        return pv[-1]
    wb, vb = ws[k], vs[k]
    best = pv[k]
    rem = cap - pw[k]
    got = best
    for i in range(k + 1, len(ws)):
        if ws[i] <= rem:
            rem -= ws[i]
            got += vs[i]
    if got > best:
        best = got
    rem = cap - wb
    got = vb
    for i in range(len(ws)):
        if i != k and ws[i] <= rem:
            rem -= ws[i]
            got += vs[i]
    if got > best:
        best = got
    if pv[k] + (cap - pw[k]) * vb // wb == best:
        return best
    gap = (pv[k] - best) * wb + (cap - pw[k]) * vb
    core_w = []
    core_v = []
    base_w = 0
    base_v = 0
    for i in range(len(ws)):
        if i < k:
            if vs[i] * wb - ws[i] * vb >= gap:
                base_w += ws[i]
                base_v += vs[i]
            else:
                core_w.append(ws[i])
                core_v.append(vs[i])
        elif i == k:
            core_w.append(ws[i])
            core_v.append(vs[i])
        elif ws[i] * vb - vs[i] * wb < gap:
            core_w.append(ws[i])
            core_v.append(vs[i])
    cap_c = cap - base_w
    if len(core_w) * cap_c <= 600000:
        core = [(w, v) for w, v in zip(core_w, core_v) if w <= cap_c]
        ub = sum(map(_second, core))
        if ub.bit_length() <= 20:
            got = base_v + swar_cap(core, cap_c, ub)
            return got if got > best else best
    threshold = best - base_v
    cpw = [0] + list(accumulate(core_w))
    cpv = [0] + list(accumulate(core_v))
    m = len(core_w)
    stack = [(0, cap_c, 0)]
    nodes = 0
    while stack:
        i, rem, val = stack.pop()
        nodes += 1
        if nodes > node_cap:
            return None
        if i == m:
            if val > threshold:
                threshold = val
            continue
        j = bisect_right(cpw, cpw[i] + rem) - 1
        bound = val + cpv[j] - cpv[i]
        if j < m:
            bound += (rem - (cpw[j] - cpw[i])) * core_v[j] // core_w[j]
        if bound <= threshold:
            continue
        stack.append((i + 1, rem, val))
        if core_w[i] <= rem:
            stack.append((i + 1, rem - core_w[i], val + core_v[i]))
    return base_v + threshold if base_v + threshold > best else best


def mitm(items, cap):
    # Packed subsets (weight in the high bits).  Enumeration sorts after
    # every doubling, so timsort only merges two sorted runs each time.
    # Both halves are cut to their Pareto frontier, then combined with a
    # monotone two-pointer scan.
    shift = sum(v for w, v in items).bit_length()
    mask = (1 << shift) - 1
    half = len(items) // 2
    frontiers = []
    for part in (items[:half], items[half:]):
        subs = [0]
        for w, v in part:
            d = (w << shift) | v
            subs += [x + d for x in subs]
            subs.sort()
        subs = subs[:bisect_right(subs, ((cap + 1) << shift) - 1)]
        frontier = []
        top = -1
        add = frontier.append
        for x in subs:
            v = x & mask
            if v > top:
                top = v
                add(x)
        frontiers.append(frontier)
    left, right = frontiers
    rw = [x >> shift for x in right]
    rv = [x & mask for x in right]
    best = 0
    j = len(right) - 1
    for x in left:
        rem = cap - (x >> shift)
        while rw[j] > rem:
            j -= 1
        cand = (x & mask) + rv[j]
        if cand > best:
            best = cand
    return best


def solve_case(ws, vs, cap):
    if cap == 0 or not ws:
        return 0
    if max(ws) <= cap and sum(ws) <= cap:
        return sum(vs)
    if cap <= 256 and len(ws) > 3000:
        # Keep only the best cap//w values of each weight: more copies
        # of one weight than that can never all be taken.
        from heapq import nlargest
        buckets = [[] for _ in range(cap + 1)]
        for w, v in zip(ws, vs):
            if w <= cap and v > 0:
                buckets[w].append(v)
        kept = []
        for w in range(1, cap + 1):
            kept += [(w, v) for v in nlargest(cap // w, buckets[w])]
        return swar_cap(kept, cap, sum(map(_second, kept)))
    items = [(w, v) for w, v in zip(ws, vs) if w <= cap and v > 0]
    if not items:
        return 0
    n = len(items)
    if sum(map(_first, items)) <= cap:
        return sum(map(_second, items))
    total_v = sum(map(_second, items))
    if n <= 14 and cap <= 2000:
        return swar_cap(items, cap, total_v)
    if n <= 30:
        ratios = [v / w for w, v in items]
        if max(ratios) < 1.6 * min(ratios):
            return mitm(items, cap)
        got = bnb(items, cap, 6000)
        return mitm(items, cap) if got is None else got
    got = bnb(items, cap, 30000)
    if got is not None:
        return got
    if n * cap <= 3000000:
        return swar_cap(items, cap, total_v)
    if n * total_v <= 3000000:
        return swar_val(items, cap, total_v)
    return bnb(items, cap, 1 << 62)


def main():
    names = os.listdir("/input")
    name = names[0]
    with open("/input/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    out = []
    pos = 1
    for _ in range(nums[0]):
        n, cap = nums[pos], nums[pos + 1]
        pos += 2
        ws = nums[pos:pos + 2 * n:2]
        vs = nums[pos + 1:pos + 2 * n:2]
        pos += 2 * n
        if n <= 14 and 0 < cap <= 2000 and ws and max(ws) <= cap \
                and sum(ws) > cap:
            items = [(w, v) for w, v in zip(ws, vs) if v > 0]
            out.append(swar_cap(items, cap, sum(vs)))
        else:
            out.append(solve_case(ws, vs, cap))
    if not os.path.isdir("/output"):
        os.makedirs("/output")
    with open("/output/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(map(str, out)) + "\n")


main()
