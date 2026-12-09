"""64-Maze Blitz solver.

Reads the batch of mazes from the one file in /input and writes one answer
per maze (fewest 4-directional steps from S to E, or -1) to /output.

Three BFS engines, picked per maze by size and wall density:
- bitset BFS (frontiers as Python int bitmasks, expanded from both ends):
  fastest on large open mazes, where the path is short relative to the area.
- bidirectional cell BFS: fastest on small/medium open mazes and when one
  endpoint sits in a small pocket (that side exhausts at once).
- plain cell BFS over a flat wall-padded grid: fastest on corridor mazes
  (serpentine / perfect), where frontiers stay tiny and paths are long.
"""
import os

# Maps '#' -> '0' and '.', 'S', 'E' -> '1' so a row parses as binary digits.
_ROW_BITS = bytes.maketrans(b'#.SE', b'0111')


def solve(data):
    tok = data.split()
    t = int(tok[0])
    i = 1
    answers = []
    for _ in range(t):
        r = int(tok[i])
        c = int(tok[i + 1])
        i += 2
        cells = r * c
        open_frac = 1.0 - b''.join(tok[i:i + r]).count(35) / cells
        if cells > 600 and open_frac > 0.60:
            answers.append(str(bitset_bfs(tok, i, r, c)))
        elif open_frac > 0.55:
            grid, w = build_grid(tok, i, r, c)
            answers.append(str(bidir_bfs(grid, w, grid.find(83), grid.find(69))))
        else:
            grid, w = build_grid(tok, i, r, c)
            answers.append(str(plain_bfs(grid, w, grid.find(83))))
        i += r
    return '\n'.join(answers) + '\n'


def build_grid(tok, i, r, c):
    """Flat bytearray grid padded with a wall border (no bounds checks,
    no row wrap). Width is c + 2."""
    w = c + 2
    border = b'#' * w
    grid = bytearray(border + b''.join(b'#' + tok[i + k] + b'#' for k in range(r)) + border)
    return grid, w


def plain_bfs(grid, w, start):
    """Level BFS; visited cells are overwritten with '#' (35)."""
    grid[start] = 35
    queue = [start]
    append = queue.append
    head = 0
    dist = 0
    while head < len(queue):
        dist += 1
        end = len(queue)
        while head < end:
            p = queue[head]
            head += 1
            q = p - 1
            cell = grid[q]
            if cell != 35:
                if cell == 69:  # 'E'
                    return dist
                grid[q] = 35
                append(q)
            q = p + 1
            cell = grid[q]
            if cell != 35:
                if cell == 69:
                    return dist
                grid[q] = 35
                append(q)
            q = p - w
            cell = grid[q]
            if cell != 35:
                if cell == 69:
                    return dist
                grid[q] = 35
                append(q)
            q = p + w
            cell = grid[q]
            if cell != 35:
                if cell == 69:
                    return dist
                grid[q] = 35
                append(q)
    return -1


def bidir_bfs(grid, w, start, target):
    """Bidirectional BFS expanding the smaller frontier.

    dist[] holds signed depths: >0 is depth+1 from S, <0 is -(depth+1)
    from E, 0 is unclaimed. A meeting gives an exact candidate; the search
    stops once depth_a + depth_b + 1 >= best, which no undiscovered path
    can beat.
    """
    dist = [0] * len(grid)
    dist[start] = 1
    dist[target] = -1
    front_a = [start]
    front_b = [target]
    depth_a = 0
    depth_b = 0
    best = -1
    while front_a and front_b:
        if best >= 0 and depth_a + depth_b + 1 >= best:
            break
        if len(front_a) <= len(front_b):
            depth_a += 1
            nd = depth_a + 1
            nxt = []
            append = nxt.append
            for p in front_a:
                q = p - 1
                if grid[q] != 35:
                    d = dist[q]
                    if d == 0:
                        dist[q] = nd
                        append(q)
                    elif d < 0:
                        cand = depth_a - d - 1
                        if best < 0 or cand < best:
                            best = cand
                q = p + 1
                if grid[q] != 35:
                    d = dist[q]
                    if d == 0:
                        dist[q] = nd
                        append(q)
                    elif d < 0:
                        cand = depth_a - d - 1
                        if best < 0 or cand < best:
                            best = cand
                q = p - w
                if grid[q] != 35:
                    d = dist[q]
                    if d == 0:
                        dist[q] = nd
                        append(q)
                    elif d < 0:
                        cand = depth_a - d - 1
                        if best < 0 or cand < best:
                            best = cand
                q = p + w
                if grid[q] != 35:
                    d = dist[q]
                    if d == 0:
                        dist[q] = nd
                        append(q)
                    elif d < 0:
                        cand = depth_a - d - 1
                        if best < 0 or cand < best:
                            best = cand
            front_a = nxt
        else:
            depth_b += 1
            nd = -depth_b - 1
            nxt = []
            append = nxt.append
            for p in front_b:
                q = p - 1
                if grid[q] != 35:
                    d = dist[q]
                    if d == 0:
                        dist[q] = nd
                        append(q)
                    elif d > 0:
                        cand = depth_b + d - 1
                        if best < 0 or cand < best:
                            best = cand
                q = p + 1
                if grid[q] != 35:
                    d = dist[q]
                    if d == 0:
                        dist[q] = nd
                        append(q)
                    elif d > 0:
                        cand = depth_b + d - 1
                        if best < 0 or cand < best:
                            best = cand
                q = p - w
                if grid[q] != 35:
                    d = dist[q]
                    if d == 0:
                        dist[q] = nd
                        append(q)
                    elif d > 0:
                        cand = depth_b + d - 1
                        if best < 0 or cand < best:
                            best = cand
                q = p + w
                if grid[q] != 35:
                    d = dist[q]
                    if d == 0:
                        dist[q] = nd
                        append(q)
                    elif d > 0:
                        cand = depth_b + d - 1
                        if best < 0 or cand < best:
                            best = cand
            front_b = nxt
    return best


def bitset_bfs(tok, i, r, c):
    """Bidirectional BFS with frontiers as int bitmasks, expanding the two
    ends alternately (a pocket side dies within a few levels, ending the
    search). Bit position is row * (c + 2) + mirrored column, so each row
    has two zero gap bits that stop shifts wrapping into the next row.
    Depth layers are kept so a meeting yields the exact distance.
    """
    w = c + 2
    open_mask = 0
    start = target = -1
    sx = sy = ex = ey = 0
    for k in range(r):
        row = tok[i + k]
        open_mask |= int(row.translate(_ROW_BITS), 2) << (k * w)
        s = row.find(b'S')
        if s >= 0:
            start = k * w + (c - 1 - s)
            sx, sy = s, k
        e = row.find(b'E')
        if e >= 0:
            target = k * w + (c - 1 - e)
            ex, ey = e, k
    manhattan = abs(sx - ex) + abs(sy - ey)
    front_a = 1 << start
    front_b = 1 << target
    vis_a = front_a
    vis_b = front_b
    layers_a = [front_a]
    layers_b = [front_b]
    depth_a = 0
    depth_b = 0
    best = -1
    turn_a = True
    while front_a and front_b:
        if best >= 0 and depth_a + depth_b + 1 >= best:
            break
        if turn_a:
            depth_a += 1
            front_a = ((front_a << 1) | (front_a >> 1) |
                       (front_a << w) | (front_a >> w)) & open_mask & ~vis_a
            if depth_a + depth_b >= manhattan:
                hit = front_a & vis_b
                if hit:
                    for k, layer in enumerate(layers_b):
                        if hit & layer:
                            cand = depth_a + k
                            if best < 0 or cand < best:
                                best = cand
                            break
            vis_a |= front_a
            layers_a.append(front_a)
        else:
            depth_b += 1
            front_b = ((front_b << 1) | (front_b >> 1) |
                       (front_b << w) | (front_b >> w)) & open_mask & ~vis_b
            if depth_a + depth_b >= manhattan:
                hit = front_b & vis_a
                if hit:
                    for k, layer in enumerate(layers_a):
                        if hit & layer:
                            cand = depth_b + k
                            if best < 0 or cand < best:
                                best = cand
                            break
            vis_b |= front_b
            layers_b.append(front_b)
        turn_a = not turn_a
    return best


if __name__ == '__main__':
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), 'rb') as f:
        data = f.read()
    out = solve(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + '.out'), 'w') as f:
        f.write(out)
