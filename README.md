# 64-Maze Blitz Solver

![make.fun](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)
![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/jakiww/64-maze-blitz-solver/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/jakiww/64-maze-blitz-solver/reward.svg)

Entry for the make.fun bounty
[64-Maze Blitz: Fastest Python Solver Wins](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142):
read a batch of up to 64 mazes from `/input/<id>.in`, write the shortest
4-directional path length from `S` to `E` (or `-1`) for each maze to
`/output/<id>.out`. Python 3.13, standard library only.

## How it works

Each maze is packed into a single Python big integer, one bit per cell.
The newline at the end of every input row doubles as a wall padding bit,
so the raw input slice already has the right shape and a left/right shift
can never wrap into the neighbouring row. One BFS layer is then expanded
with four shifts and a few AND/OR operations, all running in C:

```python
frontier = ((f << 1) | (f >> 1) | (f << w) | (f >> w)) & rest
```

`rest` holds the open cells not visited yet; the layer index at which the
exit bit appears is the answer, and an empty frontier means unreachable.

Two refinements keep the worst cases cheap:

- **Pocket probe.** The first six layers are expanded from both ends. If
  the start or exit is sealed in a small pocket, that frontier dies at
  once (answer `-1` without exploring the rest of the maze) or stays tiny
  while the other end spreads, in which case the search stays
  bidirectional. Otherwise it continues one-ended from the start side,
  reusing the layers already computed.
- **Corridor handover.** A bit-parallel layer costs the same however
  narrow the frontier is, which is wasteful inside long one-cell-wide
  corridors (perfect and serpentine mazes with answers in the thousands).
  The frontier width is sampled from layer 16 on, every 8 layers; when it
  stays at most three cells wide at two samples in a row while most of
  the maze is still unexplored, the search hands over to a per-cell layer
  BFS seeded with the current frontier, with walls and visited cells
  taken from the bit masks as a single blocked-cell bytearray. Sampling
  early is worth real time: moving the first sample from layer 32 to 16
  (and the interval from 16 to 8) cut the serpentine batch below from
  59.9 ms to 57.1 ms and the perfect-maze batch from 33.4 ms to 31.4 ms,
  with the practice test unchanged. The two-sample rule keeps a maze that
  merely squeezes through a narrow door into open space on the
  bit-parallel path, where it belongs.

Parsing is a single scan over the input bytes: headers are located with
`find`, each maze body is one slice, and the open-cell mask is built with
a byte translation plus `int(bits, 2)`, both in C. The only import is
`os`, for listing `/input`.

## Benchmarks

Measured locally with Python 3.13.7 (`time.perf_counter`, best of 7,
solver time only, batches at the 250,000-cell hidden-test cap unless
noted). The per-test cap is 0.75 s including interpreter startup.

| Batch | Time |
| --- | --- |
| Public practice test (40 mazes, ~212k cells) | 8.4 ms |
| 17 open 120x120 grids | 13.1 ms |
| 17 perfect 119x119 mazes | 31.4 ms |
| 17 serpentine 120x120 corridors | 57.1 ms |
| 17 pocket 120x120 (exit sealed, unreachable) | 1.0 ms |
| Simulated hidden-test suite (12 batches, one per described test) | 88.6 ms total |

For comparison on the same batches, a plain deque BFS needed 85.6 ms on
the practice test (about 10x longer) and a purely bit-parallel BFS
258.0 ms on the serpentine batch (about 4.5x longer); the hybrid above
takes the better side of both. End to end including interpreter startup
(`python3.13 -P -s main.py`, simulated `/input` and `/output`), the
practice test took 29 ms and the serpentine batch 79 ms.

## Verification

- All three public examples (`ex1-brief`, `ex2-edges`, `p1-practice`)
  reproduce the reference output byte for byte, including a simulated
  `/input` -> `/output` run under `python3.13 -P -s`.
- 3,013 generated mazes (820 of them unreachable) (random walls at several densities,
  perfect and braided mazes, serpentine and spiral corridors, rooms,
  caves, sealed pockets, open grids; shapes from 2x2 through 2x120,
  120x2 and 120x120) match a straightforward deque BFS reference exactly.
