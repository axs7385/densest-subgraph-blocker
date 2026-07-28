# Exact Algorithms for Tau-BDED

This repository contains exact algorithms and preprocessing routines for the
tau-Bounded-Density Edge Deletion problem (tau-BDED). Given an undirected graph
and a nonnegative threshold `tau`, the objective is to delete as few edges as
possible so that every subgraph of the residual graph has density at most
`tau`.

The repository provides two exact approaches:

- The root directory contains the ILP implementation based on CPLEX.
- [`search/`](search/) contains the standalone combinatorial branch-and-bound
  implementation used for the search experiments. It does not require CPLEX.

## Input format

Both implementations accept a simple undirected graph in DIMACS edge format:

```text
p edge <number-of-vertices> <number-of-edges>
e <first-endpoint> <second-endpoint>
...
```

Vertex identifiers may be zero- or one-based. Self-loops and parallel edges are
not supported.

## Combinatorial branch-and-bound

The search repeatedly finds a vertex set whose induced subgraph violates the
density threshold. It obtains a lower bound from the excess of this subgraph,
prunes nodes that cannot improve the incumbent, and branches by fixing candidate
edges as deleted or retained. A greedy feasible deletion set initializes the
incumbent. The implementation uses exact rational arithmetic for `tau`, supports
parallel root branching, and can optionally apply the safe preprocessing rules
before search.

Build the standalone search executable with:

```bash
cmake -S search -B build/search
cmake --build build/search -j
```

Run it as follows:

```bash
./build/search/exact_search \
  --input graph.dimacs \
  --tau 0.75 \
  --time 600 \
  --threads 4 \
  --pre formal \
  --output result.csv
```

The threshold may be supplied as a decimal or a rational number such as `3/4`.
The `--pre` option accepts `formal`, `legacy`, or `none`; `formal` selects the
preprocessing configuration used with the combinatorial algorithm in the
experiments. The time limit applies to the search after preprocessing, while
the output reports preprocessing, search, and total wall-clock times
separately.

Run the built-in exhaustive tests on all graphs with at most five vertices:

```bash
./build/search/exact_search --self-test
```

## ILP implementation

The root CMake project builds the CPLEX-based ILP executable. Set `CPLEX_ROOT` in
the root [`CMakeLists.txt`](CMakeLists.txt) to the local CPLEX installation
before configuring and building it:

```bash
cmake -S . -B build/ilp
cmake --build build/ilp -j
```

The ILP executable accepts `--input`, `--tau`, `--time`, and `--output`; run it
with `--help` for the complete command-line usage.
