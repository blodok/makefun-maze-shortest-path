"""Fastest maze shortest-path solver (pure Python 3.13 standard library).

The input file in /input holds one or more grid mazes separated by a blank
line.  For each maze we write the number of moves in a shortest S-to-E path,
or -1 when E is unreachable, one answer per line to the matching file in
/output.

Method
------
Two breadth-first searches are combined, because neither wins everywhere:

* Bit-parallel BFS.  The whole maze is one Python integer used as a bit
  set: bit ``i`` is byte ``i`` of the maze text, so the newline at the end
  of each row becomes a wall bit between rows and moves cannot wrap.
  One BFS level is then a handful of big-integer shifts/ands done in C,
  which is very fast while the shortest path is not too long.  Its cost
  grows with (path length x maze size), though, so a serpentine corridor
  or a perfect maze with a path of many thousands of moves makes it crawl.

* Cell BFS.  A plain level-by-level search over a padded list grid visits
  each reachable cell once in Python.  It is slower per cell than the
  bit-parallel search is per level on open grids, but its cost never
  depends on the path length, so it wins on corridor-like mazes.

So each maze starts bit-parallel, and at doubling checkpoints (32, 96,
224, ... levels) we look at the frontier size and the number of open
cells still unvisited.  A tiny frontier, or a wall-heavy maze whose
frontier is covering the remaining cells only slowly, means the path is
long and the search switches to cell BFS, continuing from the current
frontier with the already-visited cells marked blocked.  Open grids,
whose frontier grows steadily, stay bit-parallel to the end.
"""

import os

# bytes.translate tables.  BIT_TABLE maps an open cell ('.', 'S', 'E') to
# the character '1' and everything else ('#', newline) to '0', so the
# translated maze reversed is a binary string whose value is the open-cell
# bit mask.  CELL_TABLE maps open cells to 0 and everything else to 1.
BIT_TABLE = bytearray(b"0" * 256)
CELL_TABLE = bytearray(b"\x01" * 256)
for _ch in b".SE":
    BIT_TABLE[_ch] = 49  # ord('1')
    CELL_TABLE[_ch] = 0
BIT_TABLE = bytes(BIT_TABLE)
CELL_TABLE = bytes(CELL_TABLE)

# Built lazily on the first switch to cell BFS: EXPAND[b] is the 8 bytes
# 0/1 for the bits of b, least significant bit first.  It turns a packed
# bit mask back into one byte per cell.
EXPAND = None


def cell_bfs(grid, queue, dist, target, width):
    """Level-by-level BFS on a padded grid list (0 = open, 1 = blocked).

    ``queue`` holds the current frontier at distance ``dist`` from S;
    every cell in it is already marked blocked.  Returns the distance to
    ``target`` or -1.  The padding row/column of blocked cells around the
    grid means neighbour indices never need bounds checks.
    """
    while queue:
        dist += 1
        next_queue = []
        append = next_queue.append
        for cell in queue:
            neighbour = cell + 1
            if not grid[neighbour]:
                if neighbour == target:
                    return dist
                grid[neighbour] = 1
                append(neighbour)
            neighbour = cell - 1
            if not grid[neighbour]:
                if neighbour == target:
                    return dist
                grid[neighbour] = 1
                append(neighbour)
            neighbour = cell + width
            if not grid[neighbour]:
                if neighbour == target:
                    return dist
                grid[neighbour] = 1
                append(neighbour)
            neighbour = cell - width
            if not grid[neighbour]:
                if neighbour == target:
                    return dist
                grid[neighbour] = 1
                append(neighbour)
        queue = next_queue
    return -1


def solve(maze):
    """Shortest S-to-E path length in one maze (bytes, rows joined by LF)."""
    newline = maze.find(b"\n")
    cols = newline if newline >= 0 else len(maze)
    width = cols + 1  # row stride in the text, newline included
    rows = (len(maze) + 1) // width
    start = maze.find(b"S")
    exit_ = maze.find(b"E")
    start_row, start_col = divmod(start, width)
    exit_row, exit_col = divmod(exit_, width)
    manhattan = abs(start_row - exit_row) + abs(start_col - exit_col)
    if manhattan == 1:
        return 1
    if rows == 1 or cols == 1:
        # A corridor: reachable exactly when no wall lies between S and E.
        lo, hi = (start, exit_) if start < exit_ else (exit_, start)
        return manhattan if b"#" not in maze[lo:hi] else -1
    # S or E walled in on every side can never be part of a path.  Checking
    # this up front avoids searching a huge component for a shut-in exit.
    for row, col, index in ((start_row, start_col, start),
                            (exit_row, exit_col, exit_)):
        if ((col == 0 or maze[index - 1] == 35)
                and (col == cols - 1 or maze[index + 1] == 35)
                and (row == 0 or maze[index - width] == 35)
                and (row == rows - 1 or maze[index + width] == 35)):
            return -1

    # Bit-parallel setup: open_mask has a bit per open cell, unvisited
    # starts as every open cell except S, frontier is just S.
    open_mask = int(maze.translate(BIT_TABLE)[::-1], 2)
    wall_fraction = 1.0 - open_mask.bit_count() / (rows * cols)

    if manhattan >= 2000 or (manhattan >= 1200 and wall_fraction >= 0.42):
        # The path is certainly long, so cell BFS (whose cost ignores path
        # length) beats thousands of bit-parallel levels.  Go straight to
        # it on a padded grid: a blocked row above, and blocked cells
        # after the last row, so neighbours are always in range.
        grid = [1] * width
        grid += list(maze.translate(CELL_TABLE))
        grid += [1] * (width + 1)
        grid[start + width] = 1
        return cell_bfs(grid, [start + width], 0, exit_ + width, width)

    target = 1 << exit_
    frontier = 1 << start
    unvisited = open_mask ^ frontier
    dist = 0
    block = 32
    while True:
        for _ in range(block):
            frontier = ((frontier << 1) | (frontier >> 1)
                        | (frontier << width) | (frontier >> width)) & unvisited
            if not frontier:
                return -1
            dist += 1
            unvisited ^= frontier
            if not unvisited & target:
                return dist
        # Checkpoint: decide whether the remaining search looks like a
        # long corridor (switch to cell BFS) or an open grid whose
        # frontier is sweeping the maze (stay bit-parallel).
        frontier_count = frontier.bit_count()
        unvisited_count = unvisited.bit_count()
        if unvisited_count > 2048 and (
                frontier_count <= 8
                or (wall_fraction >= 0.42
                    and unvisited_count > frontier_count * 300)
                or (dist >= 480 and frontier_count * 4 < dist
                    and unvisited_count > frontier_count * 2000)
                or (dist >= 992
                    and unvisited_count > frontier_count * 900)):
            return switch_to_cell_bfs(maze, frontier, unvisited, dist,
                                      exit_, width)
        block *= 2


def switch_to_cell_bfs(maze, frontier, unvisited, dist, exit_, width):
    """Continue a bit-parallel BFS as a cell BFS from the same frontier."""
    global EXPAND
    if EXPAND is None:
        EXPAND = [bytes((byte >> bit) & 1 for bit in range(8))
                  for byte in range(256)]
    # Blocked = every position that is not an unvisited open cell: walls,
    # newlines and already-visited cells.  Expand that mask to one byte
    # per position, then pad like the direct cell grid.
    blocked = ((1 << len(maze)) - 1) ^ unvisited
    packed = blocked.to_bytes((len(maze) + 7) // 8, "little")
    grid = [1] * width
    grid += list(b"".join(map(EXPAND.__getitem__, packed))[:len(maze)])
    grid += [1] * (width + 1)
    # Frontier cell indices, offset by the padding row.
    queue = []
    bits = frontier
    while bits:
        lowest = bits & -bits
        queue.append(lowest.bit_length() - 1 + width)
        bits ^= lowest
    return cell_bfs(grid, queue, dist, exit_ + width, width)


def main():
    # The grader mounts the case at /input and /output and names those
    # directories in MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR; local runs
    # hand over other directories through the same variables.
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(input_dir)[0]
    with open(os.path.join(input_dir, name), "rb") as handle:
        data = handle.read()
    answers = [str(solve(maze)) for maze in data.split(b"\n\n")]
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(output_dir, stem + ".out"), "w") as handle:
        handle.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
