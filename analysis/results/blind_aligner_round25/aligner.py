import sys
from functools import lru_cache

def dp(R, Q):
    n, m = len(R), len(Q)
    # suffix tables: cost-to-go and count from (i,j)
    INF = 10**9
    cost = [[INF]*(m+1) for _ in range(n+1)]
    cnt = [[0]*(m+1) for _ in range(n+1)]
    for i in range(n, -1, -1):
        for j in range(m, -1, -1):
            if i == n and j == m:
                cost[i][j] = 0; cnt[i][j] = 1; continue
            opts = []
            if i < n and j < m:
                opts.append((0 if R[i] == Q[j] else 1, i+1, j+1))
            if j < m: opts.append((1, i, j+1))
            if i < n: opts.append((1, i+1, j))
            best = min(c + cost[a][b] for c, a, b in opts)
            cost[i][j] = best
            cnt[i][j] = sum(cnt[a][b] for c, a, b in opts if c + cost[a][b] == best)
    return cost, cnt

def enumerate_all(R, Q, cost):
    n, m = len(R), len(Q)
    out = []
    def rec(i, j, acc):
        if i == n and j == m:
            out.append(''.join(acc)); return
        if i < n and j < m:
            c = 0 if R[i] == Q[j] else 1
            if c + cost[i+1][j+1] == cost[i][j]:
                acc.append('=' if c == 0 else 'X'); rec(i+1, j+1, acc); acc.pop()
        if j < m and 1 + cost[i][j+1] == cost[i][j]:
            acc.append('I'); rec(i, j+1, acc); acc.pop()
        if i < n and 1 + cost[i+1][j] == cost[i][j]:
            acc.append('D'); rec(i+1, j, acc); acc.pop()
    rec(0, 0, [])
    return out

def blocks(ops):
    """yield (s,e,kind,a,c)"""
    a = c = 0
    k = 0
    L = len(ops)
    res = []
    while k < L:
        ch = ops[k]
        if ch in 'ID':
            e = k
            while e < L and ops[e] == ch: e += 1
            res.append((k, e, ch, a, c))
            if ch == 'D': a += e-k
            else: c += e-k
            k = e
        else:
            if ch in '=X': a += 1; c += 1
            k += 1
    return res

def moves(ops, R, Q):
    out = []
    for s, e, kind, a, c in blocks(ops):
        Lb = e - s
        base = R[a:a+Lb] if kind == 'D' else Q[c:c+Lb]
        blk = ops[s:e]
        if s > 0 and ops[s-1] == '=':
            m = R[a-1]
            if base[-1] == m:
                out.append(ops[:s-1] + blk + '=' + ops[e:])
        if e < len(ops) and ops[e] == '=':
            m = R[a+Lb] if kind == 'D' else Q[c+Lb]
            if base[0] == m:
                out.append(ops[:s] + '=' + blk + ops[e+1:])
    return out

def events(ops, R, Q):
    i = j = 0
    ev = []
    k = 0
    L = len(ops)
    while k < L:
        ch = ops[k]
        if ch == '=': i += 1; j += 1; k += 1
        elif ch == 'X':
            ev.append(('X', i, Q[j])); i += 1; j += 1; k += 1
        else:
            e = k
            while e < L and ops[e] == ch: e += 1
            n = e - k
            if ch == 'D':
                ev.append(('D', i, R[i:i+n])); i += n
            else:
                ev.append(('I', i, Q[j:j+n])); j += n
            k = e
    return ev

ORD = {'I': 0, 'D': 1, 'X': 2, '=': 3}
def key(s): return [ORD[c] for c in s]

def replay_ok(ops, R, Q):
    i = j = 0
    for ch in ops:
        if ch == '=':
            if i>=len(R) or j>=len(Q) or R[i] != Q[j]: return False
            i += 1; j += 1
        elif ch == 'X':
            if i>=len(R) or j>=len(Q) or R[i] == Q[j]: return False
            i += 1; j += 1
        elif ch == 'I':
            if j>=len(Q): return False
            j += 1
        else:
            if i>=len(R): return False
            i += 1
    return i == len(R) and j == len(Q)

RANGES = [(13, 58), (14, 57), (13, 57), (14, 58)]

def window(ev, lo, hi):
    r = []
    for t, i, s in ev:
        if t in 'XD':
            if 13 <= i < 58: r.append((t, i, s))
        else:
            if lo <= i <= hi: r.append((t, i, s))
    return tuple(r)

def solve(R, Q, check=True):
    cost, cnt = dp(R, Q)
    n_opt = cnt[0][0]
    if n_opt > 64:
        return n_opt, None
    alns = enumerate_all(R, Q, cost)
    assert len(alns) == n_opt == len(set(alns))
    S = set(alns)
    parent = {a: a for a in alns}
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for a in alns:
        if check: assert replay_ok(a, R, Q)
        for b in moves(a, R, Q):
            if check:
                assert replay_ok(b, R, Q) and b in S, (R, Q, a, b)
            parent[find(a)] = find(b)
    comps = {}
    for a in alns: comps.setdefault(find(a), []).append(a)
    reps = [min(c, key=key) for c in comps.values()]
    counts = []
    for lo, hi in RANGES:
        counts.append(len({window(events(r, R, Q), lo, hi) for r in reps}))
    return n_opt, (len(reps), counts, sorted(reps), comps)

def main(inp, outp):
    lines = open(inp).read().split('\n')
    if lines and lines[-1] == '': lines.pop()
    out = ['\t'.join(['id','n_opt','overflow','n_class','n_class_window','n_class_window_internal','n_class_window_start','n_class_window_end','representatives'])]
    tot = 0; ov = 0
    for ln in lines[1:]:
        id_, R, Q = ln.split('\t')
        n_opt, r = solve(R, Q)
        if r is None:
            ov += 1
            out.append('\t'.join([id_, str(n_opt), '1'] + ['']*6))
        else:
            nc, counts, reps, _ = r
            tot += nc
            out.append('\t'.join([id_, str(n_opt), '0', str(nc)] + [str(x) for x in counts] + ['|'.join(reps)]))
    open(outp, 'w').write('\n'.join(out) + '\n')
    print('lines', len(lines)-1, 'overflow', ov, 'classes', tot, file=sys.stderr)

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
