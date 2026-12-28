#!/usr/bin/env python3
"""Masyu: domain propagation (arc consistency + pearl forces) + MRV DFS.

Domains are bitmasks over ALL_MASKS = (0, 5, 10, 3, 6, 9, 12).
Propagation: edge agreement with decided neighbours, arc consistency
on undecided neighbours, white-pearl turn demands and black-pearl
straight legs. Branch on the cell with the fewest surviving masks.
Stdlib only.
"""
import os, sys
from collections import deque as _dq

VERT, HORIZ = 5, 10
TURNS = (3, 6, 9, 12)
ALL_MASKS = (0, 5, 10, 3, 6, 9, 12)
MIDX = {m: i for i, m in enumerate(ALL_MASKS)}
FULL = (1 << len(ALL_MASKS)) - 1
IS_SINGLE = tuple((d & (d - 1)) == 0 for d in range(128))
MASK_OF = tuple(ALL_MASKS[d.bit_length() - 1] if IS_SINGLE[d] else -1 for d in range(128))
POP = tuple(bin(d).count('1') for d in range(128))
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
TURN_MASK_BY_NEIGHBOUR = {0: frozenset((12, 6)), 1: frozenset((9, 12)), 2: frozenset((9, 3)), 3: frozenset((3, 6))}
# if a white pearl goes straight along dir pair, neighbour at dir d
# must be a turn whose bit OPP[bit] is set and which turns away:
# up neighbour turn: (12, 6); right: (9, 12); down: (9, 3); left: (3, 6)

# ND_FILTER[d][v] = mask to AND into nd given neighbour domain v:
# v uses no mask lacking the neighbour bit -> require own bit (wm);
# v uses no mask with the neighbour bit -> forbid own bit (wom);
# otherwise no filter (FULL). Works for decided and undecided v.
ND_FILTER = []
for _d in range(4):
    _own, _nb = DIRS[_d]
    _wm, _wom = BY_EDGE[_own], FULL ^ BY_EDGE[_own]
    _nwm, _nwom = BY_EDGE[_nb], FULL ^ BY_EDGE[_nb]
    ND_FILTER.append(tuple(
        _wm if (_v and not (_v & _nwom)) else (_wom if (_v and not (_v & _nwm)) else FULL)
        for _v in range(128)))
ND_FILTER = tuple(ND_FILTER)
TURN_BITS = tuple(
    sum(1 << MIDX[tm] for tm in TURN_MASK_BY_NEIGHBOUR[_d]) for _d in range(4))
_NBR_CACHE = {}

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
    whites = [i for i, p in enumerate(pearl) if p == 1]
    _key = (h, w)
    if _key in _NBR_CACHE:
        nbr_data, filt_data, boundary = _NBR_CACHE[_key]
    else:
        nbr_data = []
        filt_data = []
        boundary = []
        for idx in range(n):
            lst = []
            flt = []
            bm = FULL
            for d, nb in enumerate(nbr[idx]):
                own_bit, _nb_bit = DIRS[d]
                lst.append((nb, BY_EDGE[own_bit], FULL ^ BY_EDGE[own_bit], d,
                            1 << (MIDX[VERT] if own_bit in (1, 4) else MIDX[HORIZ])))
                if nb == -1:
                    bm &= FULL ^ BY_EDGE[own_bit]
                else:
                    flt.append((nb, ND_FILTER[d]))
            nbr_data.append(tuple(lst))
            filt_data.append(tuple(flt))
            boundary.append(bm)
        _NBR_CACHE[_key] = (nbr_data, filt_data, tuple(boundary))

    def decided_mask(dom_bit):
        return ALL_MASKS[dom_bit.bit_length() - 1] if dom_bit & (dom_bit - 1) == 0 else None

    def propagate(dom, _seed_init=None):
        """Mutate dom to arc-consistent fixpoint; False on empty domain."""
        _IS = IS_SINGLE; _MO = MASK_OF; _ND = nbr_data; _FILT = filt_data; _PL = pearl; _BM = boundary
        _NF = ND_FILTER; _DIRS = DIRS; _MIDX = MIDX
        _VERT = VERT; _HORIZ = HORIZ
        _seed = _seed_init
        while True:
            _wn = []
            queue = _dq()
            inq = bytearray(n)
            if _seed is None:
                for idx in range(n):
                    if not _IS[dom[idx]]:
                        queue.append(idx); inq[idx] = 1
            else:
                for idx in _seed:
                    for _x in (idx, *(nb for nb, _ in _FILT[idx])):
                        if not inq[_x] and not _IS[dom[_x]]:
                            queue.append(_x); inq[_x] = 1
            _seed = None
            white_relevant = False
            while queue:
                idx = queue.popleft(); inq[idx] = 0
                di = dom[idx]
                if not di:
                    return False
                if _IS[di]:
                    continue
                nd = di & _BM[idx]
                if not nd:
                    return False
                for nb, f in _FILT[idx]:
                    nd &= f[dom[nb]]
                    if not nd:
                        return False
                if _PL[idx] == 2 and nd != di:
                    # every mask in nd is a turn; legs must be straight
                    for nb, wm, wom, d, smidx in _ND[idx]:
                        if nb == -1:
                            continue
                        if nd & wm == nd:
                            nnd = dom[nb] & smidx
                            if not nnd:
                                return False
                            if nnd != dom[nb]:
                                dom[nb] = nnd
                                for _nn, _ in _FILT[nb]:
                                    if not inq[_nn] and not _IS[dom[_nn]]:
                                        queue.append(_nn); inq[_nn] = 1
                                if _IS[nnd]:
                                    white_relevant = True
                                    if _PL[nb] == 1:
                                        _wn.append(nb)
                                    for _nn, _ in _FILT[nb]:
                                        if _PL[_nn] == 1 and _IS[dom[_nn]]:
                                            _wn.append(_nn)
                if nd != di:
                    dom[idx] = nd
                    if _IS[nd]:
                        white_relevant = True
                        if _PL[idx] == 1:
                            _wn.append(idx)
                        for nb, _ in _FILT[idx]:
                            if _PL[nb] == 1 and _IS[dom[nb]]:
                                _wn.append(nb)
                    for nb, _ in _FILT[idx]:
                        if not inq[nb] and not _IS[dom[nb]]:
                            queue.append(nb); inq[nb] = 1
            if not white_relevant:
                return True
            # white-pearl decided: enforce turn demand on other side
            changed = False
            _white_dirty = []
            for idx in _wn:
                if not _IS[dom[idx]]:
                    continue
                mask = _MO[dom[idx]]
                if mask == HORIZ:
                    sides = ((3, 1), (1, 3))  # (neighbour dir, other dir)
                elif mask == VERT:
                    sides = ((0, 2), (2, 0))  # (neighbour dir, other dir)
                else:
                    continue
                for d, other in sides:
                    nb = nbr[idx][d]
                    if nb == -1:
                        continue
                    nb_dom = dom[nb]
                    if not _IS[nb_dom]:
                        continue
                    if nb_dom & TURN_BITS[d]:
                        continue
                    # this side is straight/empty: other must turn
                    onb = nbr[idx][other]
                    if onb == -1:
                        return False
                    if onb == nb:
                        continue
                    nnd = dom[onb] & TURN_BITS[other]
                    if not nnd:
                        return False
                    if nnd != dom[onb]:
                        dom[onb] = nnd
                        changed = True
                        _white_dirty.append(onb)
                        if _IS[nnd] and _PL[onb] == 1:
                            _wn.append(onb)
            if not changed:
                return True
            _seed = _white_dirty

    def dfs(dom, seed=None):
        _IS = IS_SINGLE; _PO = POP; _MO = MASK_OF
        if not propagate(dom, seed):
            return None
        # MRV
        best = -1
        best_cnt = 99
        best_deg = -1
        for idx in range(n):
            if not _IS[dom[idx]]:
                c = _PO[dom[idx]]
                if c < best_cnt:
                    best, best_cnt = idx, c
                    best_deg = -1
                    if c == 2:
                        break
                elif c == best_cnt and best_cnt > 2:
                    deg = 0
                    for nb in nbr[idx]:
                        if nb != -1 and not _IS[dom[nb]]:
                            deg += 1
                    if deg > best_deg:
                        best, best_deg = idx, deg
        if best == -1:
            # all decided: check single loop
            state = [_MO[d] for d in dom]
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
                    if len(seen) == total:
                        return state
                    return None
                if nxt in seen:
                    return None
                seen.add(nxt)
                prev, cur = cur, nxt
        d = dom[best]
        while d:
            bit = d & -d
            trial = list(dom)
            trial[best] = bit
            r = dfs(trial, {best})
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
