
#!/usr/bin/env python3
"""Masyu: domain propagation (arc consistency + pearl forces) + MRV DFS.

Domains are bitmasks over ALL_MASKS = (0, 5, 10, 3, 6, 9, 12).
Propagation: edge agreement with decided neighbours, arc consistency
on undecided neighbours, white-pearl turn demands and black-pearl
straight legs. Branch on the cell with the fewest surviving masks.
Stdlib only.
"""
import os, sys

VERT, HORIZ = 5, 10
TURNS = (3, 6, 9, 12)
ALL_MASKS = (0, 5, 10, 3, 6, 9, 12)
MIDX = {m: i for i, m in enumerate(ALL_MASKS)}
FULL = (1 << len(ALL_MASKS)) - 1
# masks by edge bit: U=1, R=2, D=4, L=8
BY_EDGE = {1: 0, 2: 0, 4: 0, 8: 0}
for _i, _m in enumerate(ALL_MASKS):
    for _b in (1, 2, 4, 8):
        if _m & _b:
            BY_EDGE[_b] |= 1 << _i
OPP = {1: 4, 2: 8, 4: 1, 8: 2}
EDGE_BIT = {1: (1, 4), 2: (2, 8), 4: (4, 1), 8: (8, 2)}
# neighbour direction index: 0 up, 1 right, 2 down, 3 left
DIRS = ((1, 4), (2, 8), (4, 1), (8, 2))  # (own bit, neighbour bit)
TURN_MASK_BY_NEIGHBOUR = {0: (12, 6), 1: (9, 12), 2: (9, 3), 3: (3, 6)}
# if a white pearl goes straight along dir pair, neighbour at dir d
# must be a turn whose bit OPP[bit] is set and which turns away:
# up neighbour turn: (12, 6); right: (9, 12); down: (9, 3); left: (3, 6)

def _solve(grid):
    h = len(grid)
    w = len(grid[0]) if h else 0
    n = h * w
    pearl = [0] * n
    dom0 = [FULL] * n
    for r in range(h):
        for c, ch in enumerate(grid[r]):
            idx = r * w + c
            if ch == 'W':
                pearl[idx] = 1
                dom0[idx] = (1 << MIDX[VERT]) | (1 << MIDX[HORIZ])
            elif ch == 'B':
                pearl[idx] = 2
                d = 0
                for m in TURNS:
                    d |= 1 << MIDX[m]
                dom0[idx] = d
    nbr = []
    for r in range(h):
        for c in range(w):
            nbr.append((
                (r - 1) * w + c if r > 0 else -1,
                r * w + c + 1 if c + 1 < w else -1,
                (r + 1) * w + c if r + 1 < h else -1,
                r * w + c - 1 if c > 0 else -1))
    sys.setrecursionlimit(10000)

    def decided_mask(dom_bit):
        return ALL_MASKS[dom_bit.bit_length() - 1] if dom_bit & (dom_bit - 1) == 0 else None

    def propagate(dom):
        """Mutate dom to arc-consistent fixpoint; False on empty domain."""
        changed = True
        while changed:
            changed = False
            for idx in range(n):
                if not dom[idx]:
                    return False
                if dom[idx] & (dom[idx] - 1) == 0:
                    continue
                nd = dom[idx]
                for d, nb in enumerate(nbr[idx]):
                    own_bit, nb_bit = DIRS[d]
                    if nb == -1:
                        nd &= FULL ^ BY_EDGE[own_bit]
                        if not nd:
                            return False
                        continue
                    nb_dom = dom[nb]
                    if nb_dom & (nb_dom - 1) == 0:
                        nb_mask = ALL_MASKS[nb_dom.bit_length() - 1]
                        if nb_mask & nb_bit:
                            nd &= BY_EDGE[own_bit]
                        else:
                            nd &= FULL ^ BY_EDGE[own_bit]
                    else:
                        has = nb_dom & BY_EDGE[nb_bit]
                        lacks = nb_dom & (FULL ^ BY_EDGE[nb_bit])
                        if not has:
                            nd &= FULL ^ BY_EDGE[own_bit]
                        elif not lacks:
                            nd &= BY_EDGE[own_bit]
                    if not nd:
                        return False
                if pearl[idx] == 2 and nd:
                    # every mask in nd is a turn; legs must be straight
                    for d, nb in enumerate(nbr[idx]):
                        if nb == -1:
                            continue
                        with_edge = nd & BY_EDGE[DIRS[d][0]]
                        if with_edge and with_edge == nd:
                            straight = VERT if DIRS[d][0] in (1, 4) else HORIZ
                            if not (dom[nb] >> MIDX[straight]) & 1:
                                return False
                            nnd = dom[nb] & (1 << MIDX[straight])
                            if nnd != dom[nb]:
                                dom[nb] = nnd
                                changed = True
                if nd != dom[idx]:
                    dom[idx] = nd
                    changed = True
            # white-pearl decided: enforce turn demand on other side
            for idx in range(n):
                if pearl[idx] != 1 or dom[idx] & (dom[idx] - 1):
                    continue
                mask = ALL_MASKS[dom[idx].bit_length() - 1]
                if mask == HORIZ:
                    sides = ((3, 1), (1, 3))  # (neighbour dir, other dir)
                    for d, other in sides:
                        nb = nbr[idx][d]
                        if nb == -1:
                            continue
                        nb_dom = dom[nb]
                        if nb_dom & (nb_dom - 1) == 0:
                            if ALL_MASKS[nb_dom.bit_length() - 1] in TURN_MASK_BY_NEIGHBOUR[d]:
                                continue
                            # this side is straight/empty: other must turn
                            onb = nbr[idx][other]
                            if onb == -1:
                                return False
                            if onb == nb:
                                continue
                            turn_bits = 0
                            for tm in TURN_MASK_BY_NEIGHBOUR[other]:
                                turn_bits |= 1 << MIDX[tm]
                            nnd = dom[onb] & turn_bits
                            if not nnd:
                                return False
                            if nnd != dom[onb]:
                                dom[onb] = nnd
                                changed = True
                elif mask == VERT:
                    for d, other in ((0, 2), (2, 0)):
                        nb = nbr[idx][d]
                        if nb == -1:
                            continue
                        nb_dom = dom[nb]
                        if nb_dom & (nb_dom - 1):
                            continue
                        if ALL_MASKS[nb_dom.bit_length() - 1] in TURN_MASK_BY_NEIGHBOUR[d]:
                            continue
                        onb = nbr[idx][other]
                        if onb == -1:
                            return False
                        turn_bits = 0
                        for tm in TURN_MASK_BY_NEIGHBOUR[other]:
                            turn_bits |= 1 << MIDX[tm]
                        nnd = dom[onb] & turn_bits
                        if not nnd:
                            return False
                        if nnd != dom[onb]:
                            dom[onb] = nnd
                            changed = True
        # premature-cycle prune over decided loop cells
        parent = list(range(n))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        decided = []
        for idx in range(n):
            if decided_mask(dom[idx]):
                decided.append(idx)
        for idx in decided:
            mask = decided_mask(dom[idx])
            for d, nb in enumerate(nbr[idx]):
                if nb > idx and decided_mask(dom[nb]) and (mask & DIRS[d][0]):
                    if find(idx) == find(nb):
                        root = find(idx)
                        if any(find(d2) != root for d2 in decided):
                            return False
                        if any(pearl[i] and decided_mask(dom[i]) is None for i in range(n)):
                            return False
                    else:
                        parent[find(nb)] = find(idx)
        return True

    def dfs(dom):
        if not propagate(dom):
            return None
        # MRV
        best = -1
        best_cnt = 99
        for idx in range(n):
            if dom[idx] & (dom[idx] - 1):
                c = dom[idx].bit_count()
                if c < best_cnt:
                    best, best_cnt = idx, c
                    if c == 2:
                        break
        if best == -1:
            # all decided: check single loop
            state = [ALL_MASKS[d.bit_length() - 1] for d in dom]
            start = next((i for i, m in enumerate(state) if m), -1)
            if start == -1:
                return None
            total = sum(1 for m in state if m)
            seen = {start}
            cur, prev = start, -1
            while True:
                nxt = -1
                m = state[cur]
                for d, nb in enumerate(nbr[cur]):
                    if nb != -1 and nb != prev and (m & DIRS[d][0]):
                        nxt = nb
                        break
                if nxt == -1:
                    return None
                if nxt == start:
                    return state if len(seen) == total else None
                if nxt in seen:
                    return None
                seen.add(nxt)
                prev, cur = cur, nxt
        d = dom[best]
        while d:
            bit = d & -d
            trial = list(dom)
            trial[best] = bit
            r = dfs(trial)
            if r is not None:
                return r
            d ^= bit
        return None

    state = dfs(list(dom0))
    if state is None:
        return None
    out = []
    for r in range(h):
        out.append(''.join('-' if state[r * w + c] & 2 else '.' for c in range(w - 1)))
    for r in range(h - 1):
        out.append(''.join('|' if state[r * w + c] & 4 else '.' for c in range(w)))
    return out

def solve_text(data):
    lines = data.split('\n')
    pos = 0
    out = []
    while pos < len(lines):
        if not lines[pos].strip():
            pos += 1
            continue
        t = int(lines[pos].strip())
        pos += 1
        for _ in range(t):
            r, c = map(int, lines[pos].split())
            pos += 1
            grid = lines[pos:pos + r]
            pos += r
            sol = _solve(grid)
            if sol is None:
                out.extend(['.' * (c - 1)] * r)
                out.extend(['.' * c] * (r - 1))
            else:
                out.extend(sol)
    return '\n'.join(out) + ('\n' if out else '')

def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR')
    if in_dir and out_dir:
        try:
            names = sorted(n for n in os.listdir(in_dir) if n.endswith('.in'))
        except OSError:
            names = []
        if names:
            for name in names:
                with open(os.path.join(in_dir, name), 'rb') as f:
                    data = f.read().decode()
                os.makedirs(out_dir, exist_ok=True)
                with open(os.path.join(out_dir, name[:-3] + '.out'), 'w') as f:
                    f.write(solve_text(data))
            return
    sys.stdout.write(solve_text(sys.stdin.read()))

if __name__ == '__main__':
    main()
