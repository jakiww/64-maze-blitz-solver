"""64-Maze Blitz solver: shortest 4-directional path per maze, fast.

Strategy
--------
Each maze is packed into one Python big integer, one bit per cell, with an
extra wall bit after every row (the row's newline doubles as that padding,
so the rows of the input slice are already the right shape and a left/right
shift can never wrap into the neighbouring row).  A whole BFS layer is then
expanded with four shifts and a few AND/OR operations, all executed in C:

    frontier = ((f << 1) | (f >> 1) | (f << w) | (f >> w)) & rest

where ``rest`` holds the open cells not visited yet.  The layer index at
which the exit bit appears is the answer; an empty frontier means -1.

Two refinements keep the worst cases cheap:

* The first six layers are expanded from both ends.  If one end is shut in
  a small pocket its frontier dies (answer -1 at once) or stays tiny while
  the other end spreads, in which case the search stays bidirectional.
  Otherwise it continues one-ended from the start side, reusing the layers
  already computed.
* Bit-parallel layers cost the same however narrow the frontier is, which
  is wasteful inside long one-cell-wide corridors (perfect / serpentine
  mazes, answers in the thousands).  The frontier width is therefore
  sampled from layer 16 on, every 8 layers; when it stays at most three
  cells wide at two samples in a row while most of the maze is still
  unexplored, the search hands over to a plain per-cell layer BFS seeded
  with the current frontier and the visited set taken from the bit masks.
  Sampling early matters: every layer spent bit-parallel inside a corridor
  costs as much as a layer across a whole open grid.
"""

import os

# '#', newline -> '0' (wall / row padding); '.', 'S', 'E' -> '1' (open).
_BITS = bytes.maketrans(b"#\n.SE", b"00111")
# '0'/'1' characters -> raw 0/1 bytes, for the per-cell fallback's grid.
_RAW = bytes.maketrans(b"01", b"\x00\x01")


def _layer_bfs(pad, width, rest, frontier, dist):
    """Per-cell layer BFS continuing a bit-parallel search.

    ``rest`` is the mask of open cells not yet visited, ``frontier`` the
    mask of cells at distance ``dist`` from the start.  Blocked cells
    (walls plus everything already visited) become a bytearray so each
    neighbour test is a single lookup.  A guard row of blocked cells is
    added above and below; the newline padding bit at each row's end is
    already blocked, so no bounds checks are needed.
    """
    size = len(pad)
    blocked = ((1 << size) - 1) ^ rest
    bits = bin(blocked)[2:].rjust(size, "0").encode().translate(_RAW)
    vis = bytearray(b"\x01") * width + bytearray(bits) + bytearray(b"\x01") * width
    exit_cell = pad.find(69) + width  # 'E', shifted by the guard row
    cells = []
    f = frontier
    while f:
        low = f & -f
        cells.append(size - low.bit_length() + width)
        f ^= low
    while cells:
        nxt = []
        append = nxt.append
        dist += 1
        for u in cells:
            v = u - 1
            if not vis[v]:
                if v == exit_cell:
                    return dist
                vis[v] = 1
                append(v)
            v = u + 1
            if not vis[v]:
                if v == exit_cell:
                    return dist
                vis[v] = 1
                append(v)
            v = u - width
            if not vis[v]:
                if v == exit_cell:
                    return dist
                vis[v] = 1
                append(v)
            v = u + width
            if not vis[v]:
                if v == exit_cell:
                    return dist
                vis[v] = 1
                append(v)
        cells = nxt
    return -1


def _solve_maze(pad, width):
    size = len(pad)
    open_mask = int(pad.translate(_BITS), 2)
    front_a = 1 << (size - 1 - pad.find(83))  # 'S'
    front_b = 1 << (size - 1 - pad.find(69))  # 'E'
    target = front_b
    rest_a = open_mask ^ front_a
    dist_a = 0

    if size >= 2500:
        # Probe from both ends: catches a start/exit sealed in a pocket.
        rest_b = open_mask ^ front_b
        seen_a = front_a
        seen_b = front_b
        dist_b = 0
        for _ in range(6):
            front_a = (
                (front_a >> 1) | (front_a << 1) | (front_a >> width) | (front_a << width)
            ) & rest_a
            rest_a ^= front_a
            seen_a |= front_a
            dist_a += 1
            if front_a & seen_b:
                return dist_a + dist_b
            if not front_a:
                return -1
            front_b = (
                (front_b >> 1) | (front_b << 1) | (front_b >> width) | (front_b << width)
            ) & rest_b
            rest_b ^= front_b
            seen_b |= front_b
            dist_b += 1
            if front_b & seen_a:
                return dist_a + dist_b
            if not front_b:
                return -1
        width_a = front_a.bit_count()
        width_b = front_b.bit_count()
        if (width_b <= 2 < width_a - 2) or (width_a <= 2 < width_b - 2):
            # One end is confined: stay bidirectional until it dies or meets.
            streak = 0
            open_count = 0
            next_check = dist_a + dist_b + 32
            while True:
                front_a = (
                    (front_a >> 1)
                    | (front_a << 1)
                    | (front_a >> width)
                    | (front_a << width)
                ) & rest_a
                rest_a ^= front_a
                seen_a |= front_a
                dist_a += 1
                if front_a & seen_b:
                    return dist_a + dist_b
                if not front_a:
                    return -1
                front_b = (
                    (front_b >> 1)
                    | (front_b << 1)
                    | (front_b >> width)
                    | (front_b << width)
                ) & rest_b
                rest_b ^= front_b
                seen_b |= front_b
                dist_b += 1
                if front_b & seen_a:
                    return dist_a + dist_b
                if not front_b:
                    return -1
                if dist_a + dist_b >= next_check:
                    next_check += 32
                    if front_a.bit_count() <= 3 and front_b.bit_count() <= 3:
                        if not open_count:
                            open_count = open_mask.bit_count()
                        if rest_a.bit_count() * 3 > open_count:
                            streak += 1
                            if streak >= 2:
                                return _layer_bfs(pad, width, rest_a, front_a, dist_a)
                        else:
                            streak = 0
                    else:
                        streak = 0

    # One-ended bit-parallel BFS from the start side.
    rest = rest_a
    front = front_a
    dist = dist_a
    streak = 0
    open_count = 0
    next_check = 16 if size >= 3600 else 1 << 30
    while front:
        if front & target:
            return dist
        if dist == next_check:
            next_check += 8
            if front.bit_count() <= 3:
                if not open_count:
                    open_count = open_mask.bit_count()
                if rest.bit_count() * 3 > open_count:
                    streak += 1
                    if streak >= 2:
                        return _layer_bfs(pad, width, rest, front, dist)
                else:
                    streak = 0
            else:
                streak = 0
        front = ((front >> 1) | (front << 1) | (front >> width) | (front << width)) & rest
        rest ^= front
        dist += 1
    return -1


def solve(data):
    """Answer a whole batch: input bytes -> output bytes, one line per maze."""
    answers = []
    pos = data.find(b"\n")
    total = int(data[:pos])
    pos += 1
    for _ in range(total):
        newline = data.find(b"\n", pos)
        space = data.find(b" ", pos)
        rows = int(data[pos:space])
        cols = int(data[space + 1 : newline])
        pos = newline + 1
        width = cols + 1  # row characters plus their newline padding bit
        size = rows * width
        pad = data[pos : pos + size]
        pos += size
        answers.append(str(_solve_maze(pad, width)))
    return ("\n".join(answers) + "\n").encode()


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as handle:
        data = handle.read()
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open("/output/" + out_name, "wb") as handle:
        handle.write(solve(data))


if __name__ == "__main__":
    main()
