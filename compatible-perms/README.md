# Compatible permutations via Schur-complement extensions

Paper source and verification code for *Schur-complement extensions of compatible
permutations for low-PAPR NOMA codebooks* (C. Li, C. Riera, P. Stănică, SETA 2026).

Two permutations π, σ of {1,…,n} are *compatible* if Q_π + Q_σ is bent (n even) or
near-bent (n odd), where Q_π(x) = Σ x_{π(i)} x_{π(i+1)}. Equivalently, A_π + A_σ is
nonsingular over F_2 (n even) or has rank n−1 (n odd), where A_π is the adjacency
matrix of the path π(1)−π(2)−⋯−π(n). All computations below are exact Gaussian
elimination over F_2.

## Layout

For a single entry point that regenerates and verifies every result for n ≥ 8, see
[`pipeline/`](pipeline/README.md) (`python3 pipeline/run_all.py verify`).


```
paper/    main.tex, main.pdf           the revised manuscript
verify/   scripts that check every computational claim in the paper
search/   scripts that search for compatible sets (how the examples were found)
```

## Setup

Python 3.8+ with `numpy` and `networkx`:

```bash
pip install -r requirements.txt
```

Run every command from the folder containing this README. Running times are for a
single laptop core.

## verify/: checking the claims in the paper

| Script | What it checks | Time |
|---|---|---|
| `paper_tables.py` | Reads every block and seed table directly from `paper/main.tex` and checks it: the stated relabeling θ maps row k to row k+1 (row k+3 for n = 16); the blocks (`tab:self_ext_8`, `tab:self_ext_10`) are compatible and self-extendable, with b = 1 on 40 of 105 and 36 of 153 pairs; every seed table (`tab:seed12`, `tab:seed14`, `tab:seed16`, `tab:seed18`, `tab:seed24`) is compatible and passes ab = bc = 0 with its blocks; direct rank checks of the extended sets in two further dimensions. Any copy error in the typeset tables makes it fail | ~1 s |
| `seven.py` | Corollary `cor:uniform15` for n = 7: the 28 translates of four paths under (1 2 3 4 5 6 7) are distinct and pairwise compatible (rank 6), and the orbit reduction to 54 comparisons agrees | <1 s |
| `eighteen.py` | Theorem `thm:18`: the 18 blocks in S_10 and the seeds for d = 12, 16, 18, 24, all 153 pairs plus direct rank checks (`--results` uses the stored sets) | ~1 min |
| `verify.py` | Shared F_2 routines, plus checks of the self-extension families in dimensions 4, 6, 8 (entries (a, b) per pair), the worked example with seeds in S_6 and blocks in S_4, and the size-9 seeds in dimensions 6, 10, 12 from the earlier (SETA) version | ~10 s |
| `fifteen.py` | The 15-path construction (Theorem `thm:18`, Tables `tab:self_ext_8` and `tab:seed14`): the seeds in dimensions 8, 10, 12, 14 and the block set in S_8; the list of b = 1 comparisons; the test ab = bc = 0 on all 105 pairs; the orbit reduction to 21 comparisons; direct rank checks for k = 1, 2 | ~1 min |
| `fifteen_example.py` | Prints the 15 paths in dimension 8, the 21 comparisons with (b, c) and a, and the worked pair | ~1 min |
| `sixcount.py` | Dimension 6 (entry n = 6 of Table `tab:bounds`): numbers of compatible families containing I_6 of each size, ordinary (paths up to reversal) and self-extendable (oriented paths); maxima 9 and 8 | ~1 min |
| `search6.py` | M(6) = 9; the largest self-extendable set in S_6 has size 8; 512 such sets contain I_6, in 32 classes under relabelling and global reversal | ~5 min |

```bash
python3 verify/paper_tables.py
python3 verify/seven.py
python3 verify/eighteen.py --results
```

## search/: finding compatible sets

| Script | Purpose |
|---|---|
| `core.py` | Fast F_2 routines: adjacency rows, inverse, endpoint entries |
| `find15.py` | Finds a largest compatible set in S_8 invariant under γ = (1 2 3 4 5): orbits → admissible orbits → orbit graph → maximum clique. `self` also requires the self-extension test ab = 0 of Theorem `Th-CS-self-extension` (usable as blocks); `plain` requires compatibility only. Both give 15 (3 orbits) |
| `blocks.py` | The same exhaustive orbit search for other relabelling groups of S_8 |
| `orbit_clique.py` | Block-set search in S_10 from a random pool of orbits |
| `local_exh.py` | Block-set search in S_10: all orbits compatible with a random starting orbit, then the exact maximum clique |
| `seeds.py` | Searches for seeds in S_d matching a given orbit block set (a = 0 wherever b = 1) |

```bash
python3 search/find15.py self
```

## Search results so far

Largest self-extendable (pairwise compatible, ab = 0) block sets found:

| Block length | Symmetry | Method | Largest |
|---|---|---|---|
| 8 | (1 2 3 4 5) | exhaustive over orbits | 15 |
| 8 | (1 2 3)(4 5 6) | exhaustive over orbits | 15 |
| 8 | 7-cycle | exhaustive over orbits | 14 |
| 8 | (1234)(5678), (123456)(78) | exhaustive over orbits | 12 |
| 10 | (1 2 3 4 5)(6 7 8 9 10) | exact maximum around 36 random starting orbits | 15 |

These searches only use orbits of full size. Whether 15 is the largest self-extendable
set in S_8 without a symmetry assumption is open.

## Eighteen paths from blocks of length 10

A block set of **18 paths in S_10** (two orbits under the 9-cycle (1 2 … 9), vertex 10
fixed) is self-extendable. Under this symmetry 18 is exactly the maximum: there are 5,784
admissible orbits and 192 edges in the orbit graph (`search/all9.py`). The chosen block set
and orientation has the fewest b = 1 pairs (36 of 153).

Seeds were found for d = 12, 16, 18, 24; with the blocks themselves (d = 10) this gives
compatible sets of size 18 in every even dimension n ≥ 10 except n = 14:

| d | Relabelling used for the seeds | Dimensions covered |
|---|---|---|
| 10 | the block set itself | 10, 20, 30, … |
| 12 | 9-cycle | 12, 22, 32, … |
| 16 | four 3-cycles (order-3 subgroup) | 16, 26, 36, … |
| 18 | two 9-cycles | 18, 28, 38, … |
| 24 | 9-cycle, 9-cycle, 3-cycle, 3-cycle | 24, 34, 44, … |

Check all of them directly (all 153 pairs plus rank checks in two extended dimensions):

```bash
python3 verify/eighteen.py --results
```

**Why there are no seed orbits of size 9 in dimension 16 (proved), and dimension 14 (observed).**
Let τ consist of c disjoint 3-cycles and f fixed points, and let P be its permutation matrix. For a fixed
point x of τ, column x of A_p + A_{τp} equals (I + P)A_p e_x, so the f columns at fixed points lie in the
image of I + P, which has dimension 2c over F_2. Hence f > 2c implies p ≁ τp for every p. An element θ of
order 9 on 16 labels has θ³ with c = 3 and f = 7 > 6, so no θ-orbit of size 9 passes the within-orbit test
(shift s = 3); this is why the d = 16 seeds use the order-3 relabelling. For d = 14 one has c = 3, f = 5 ≤ 2c,
so the argument does not apply; the weaker observation that p ∼ τp never occurs when f > c (24 combinations,
n ≤ 18, random samples) remains unproved.

| Script (in `search/`, run from that folder) | Purpose |
|---|---|
| `sweep_groups.py` | Sweep of relabelling groups of S_10 for large self-extendable block sets |
| `all9.py` | Exact search under the 9-cycle: all admissible orbits (`list`), orbit graph (`graph`) |
| `nbhd9.py` | All orbits compatible with a given starting orbit |
| `seeds9.py`, `seeds9b.py` | Seed search with two 9-element orbits (`seeds9b.py` takes the relabelling as an argument) |
| `seedsH.py` | Seed search under the order-3 subgroup (six 3-element orbits) |
| `ext_seeds.py` | Seeds obtained by attaching 2 or 4 vertices to an existing 18-path set (no solution for 14 or 16) |

Data files: `blocks9.json` (block representatives), `all9_V.json` (all admissible orbits),
`all9_maxcliques.json` (the 192 maximum block sets), `verify/eighteen_results.json` (all
verified block and seed sets).
