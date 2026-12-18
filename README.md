# Hybrid bit-parallel / cell BFS maze solver

Entry for the make.fun bounty "Fastest Python 3.13 Maze Shortest-Path
Solver". `main.py` (pure Python standard library) reads the mazes in
`/input/<id>.in` and writes one shortest-path length per maze (or -1)
to `/output/<id>.out`.

Each maze starts with a bit-parallel breadth-first search: the maze is a
single Python integer used as a bit set, so one BFS level is a few
big-integer operations in C. That is fastest on open grids, but its cost
grows with path length times maze size, so corridor-like mazes (a tiny
frontier, or a wall-heavy maze covered only slowly) switch at a
checkpoint to a plain cell-by-cell BFS continuing from the same
frontier, whose cost depends only on the number of reachable cells.
