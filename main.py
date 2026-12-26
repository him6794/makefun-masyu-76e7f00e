#!/usr/bin/env python3
"""Masyu: cell-by-cell DFS over edge masks, DSU premature-cycle prune.

Each cell takes an edge mask (U=1, R=2, D=4, L=8): 0 empty, or a
pairing (5 vertical, 10 horizontal, 3/6/9/12 turns). Assigned
neighbours must agree on the shared edge. White pearls go straight
and need a turn in at least one adjacent cell along the line;
black pearls turn and need straight neighbours on both legs.
A union-find over loop cells prunes a cycle that closes before all
pearls are placed. Stdlib only.
"""

import os
import sys

VERT, HORIZ = 5, 10
TURNS = (3, 6, 9, 12)  # U|R, D|R, U|L, D|L
ALL_MASKS = (0, 5, 10, 3, 6, 9, 12)
# masks with a given edge bit
HAS = {1: (5, 3, 9), 2: (10, 3, 6), 4: (5, 6, 12), 8: (10, 9, 12)}


def _solve(grid):
    h = len(grid)
    w = len(grid[0]) if h else 0
    n = h * w
    pearl = [0] * n  # 0 none, 1 white, 2 black
    allowed = [ALL_MASKS] * n
    for r in range(h):
        for c, ch in enumerate(grid[r]):
            idx = r * w + c
            if ch == 'W':
                pearl[idx] = 1
                allowed[idx] = (5, 10)
            elif ch == 'B':
                pearl[idx] = 2
                allowed[idx] = TURNS
    nbr = []  # per cell: (up, right, down, left) indices or -1
    for r in range(h):
        for c in range(w):
            nbr.append((idx_up(r, c, w), idx_right(r, c, w),
                        idx_down(r, c, w, h), idx_left(r, c, w)))
    state = [-1] * n  # -1 undecided, else mask
    parent = list(range(n))
    sys.setrecursionlimit(10000)

    def find(x):
        # No path compression: unions/restores must restore the exact
        # parent array, compression would leave stale links behind.
        while parent[x] != x:
            x = parent[x]
        return x

    def pearl_ok(idx, mask):
        """Check pearl rules whose neighbours are all decided."""
        r, c = divmod(idx, w)
        up, right, down, left = nbr[idx]
        if pearl[idx] == 1:  # white: straight, >=1 adjacent turn
            if mask == HORIZ:  # needs turn on left and/or right
                left_ok = right_ok = None
                if left == -1:
                    left_ok = False
                elif state[left] != -1:
                    left_ok = state[left] in (3, 6)
                if right == -1:
                    right_ok = False
                elif state[right] != -1:
                    right_ok = state[right] in (9, 12)
                if left_ok is None or right_ok is None:
                    return True
                return left_ok or right_ok
            # vertical: needs turn above and/or below
            up_ok = down_ok = None
            if up == -1:
                up_ok = False
            elif state[up] != -1:
                up_ok = state[up] in (12, 6)
            if down == -1:
                down_ok = False
            elif state[down] != -1:
                down_ok = state[down] in (9, 3)
            if up_ok is None or down_ok is None:
                return True
            return up_ok or down_ok
        if pearl[idx] == 2:  # black: turn, neighbours straight
            # (neighbour index, required mask)
            need = []
            if mask & 1:
                need.append((up, VERT))
            if mask & 2:
                need.append((right, HORIZ))
            if mask & 4:
                need.append((down, VERT))
            if mask & 8:
                need.append((left, HORIZ))
            for nb, req in need:
                if nb == -1 or state[nb] == -1:
                    return True
                if state[nb] != req:
                    return False
            return True
        return True

    def neighbours_ok(idx, mask):
        up, right, down, left = nbr[idx]
        if (up == -1 and mask & 1) or (right == -1 and mask & 2) \
                or (down == -1 and mask & 4) or (left == -1 and mask & 8):
            return False
        if up != -1 and state[up] != -1 and bool(mask & 1) != bool(state[up] & 4):
            return False
        if right != -1 and state[right] != -1 and bool(mask & 2) != bool(state[right] & 8):
            return False
        if down != -1 and state[down] != -1 and bool(mask & 4) != bool(state[down] & 1):
            return False
        if left != -1 and state[left] != -1 and bool(mask & 8) != bool(state[left] & 2):
            return False
        return True

    def dfs(pos):
        if pos == n:
            # Single loop check: walk from any loop cell.
            start = next((i for i, m in enumerate(state) if m), -1)
            if start == -1:
                return False
            total = sum(1 for m in state if m)
            seen = {start}
            cur, prev = start, -1
            while True:
                nxt = -1
                m = state[cur]
                up, right, down, left = nbr[cur]
                for nb, bit in ((up, 1), (right, 2), (down, 4), (left, 8)):
                    if nb != -1 and nb != prev and (m & bit):
                        nxt = nb
                        break
                if nxt == -1:
                    return False
                if nxt == start:
                    return len(seen) == total
                if nxt in seen:
                    return False
                seen.add(nxt)
                prev, cur = cur, nxt
        # Find next undecided cell (reading order).
        while pos < n and state[pos] != -1:
            pos += 1
        if pos >= n:
            return dfs(n)
        idx = pos
        # Candidate masks filtered by pearl type and assigned neighbours.
        for mask in allowed[idx]:
            if not neighbours_ok(idx, mask):
                continue
            state[idx] = mask
            ok = pearl_ok(idx, mask)
            if ok:
                # Pearl rules of already-decided neighbours may now close.
                up, right, down, left = nbr[idx]
                for nb in (up, right, down, left):
                    if nb != -1 and state[nb] != -1 and pearl[nb] and not pearl_ok(nb, state[nb]):
                        ok = False
                        break
            if ok and mask:
                # DSU: union with decided loop neighbours; prune cycle.
                up, right, down, left = nbr[idx]
                roots = []
                for nb, bit in ((up, 1), (right, 2), (down, 4), (left, 8)):
                    if nb != -1 and (mask & bit) and state[nb] > 0:
                        roots.append(find(nb))
                cycle = len(roots) == 2 and roots[0] == roots[1]
                if cycle and any(state[j] == -1 and pearl[j] for j in range(n)):
                    ok = False
                if ok:
                    changed = []
                    for rt in roots:
                        ri = find(idx)
                        if ri != rt:
                            changed.append((ri, parent[ri]))
                            parent[ri] = rt
                    if dfs(pos + 1):
                        return True
                    for ri, old in reversed(changed):
                        parent[ri] = old
            elif ok:
                if dfs(pos + 1):
                    return True
            state[idx] = -1
        return False

    if dfs(0):
        out = []
        for r in range(h):
            out.append(''.join(
                '-' if state[r * w + c] & 2 else '.'
                for c in range(w - 1)))
        for r in range(h - 1):
            out.append(''.join(
                '|' if state[r * w + c] & 4 else '.'
                for c in range(w)))
        return out
    return None


def idx_up(r, c, w):
    return (r - 1) * w + c if r > 0 else -1


def idx_right(r, c, w):
    return r * w + c + 1 if c + 1 < w else -1


def idx_down(r, c, w, h):
    return (r + 1) * w + c if r + 1 < h else -1


def idx_left(r, c, w):
    return r * w + c - 1 if c > 0 else -1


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
