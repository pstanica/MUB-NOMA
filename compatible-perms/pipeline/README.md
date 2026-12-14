# Pipeline: compatible sets for n ≥ 8

One entry point, `run_all.py`, regenerates and verifies every result on compatible sets for n ≥ 8:
the 15-path sets (blocks of length 8), the 18-path sets (blocks of length 10), their seeds, the
coverage of all dimensions, the 3-cycle obstruction experiment, and LaTeX tables.

Notation follows the paper: seeds `π`, blocks `ρ`, relabellings `ω`, orbit exponent `k`. Seed
π_{i,k} = ω_d^k π_i is matched with block ρ_{i,k} = ω_t^k ρ_i, and is extended by translated copies of
its block to dimensions d + t, d + 2t, ….

## Requirements

Python 3.8+ and `networkx` (`pip install networkx`).

## Commands

Run from this folder. Everything is printed and also written to `output/`.

| Command | What it does | Time |
|---|---|---|
| `python3 run_all.py verify` | Verifies the 9 published constructions pair by pair, plus rank checks in dimensions d + t, d + 2t and d + t + 1 | ~1 s |
| `python3 run_all.py coverage` | Best size for every 8 ≤ n ≤ 40 (odd n by the lift from n − 1) | ~1 s |
| `python3 run_all.py tables` | LaTeX tables of all constructions and the coverage → `output/tables.tex` | ~1 s |
| `python3 run_all.py experiment` | 3-cycle obstruction: P(p ∼ τp) for c three-cycles and f fixed points | ~3 s |
| `python3 run_all.py search` | Re-derives block and seed sets from scratch (see below) → `output/search_results.json` | 20–60 min |
| `python3 run_all.py all` | All of the above | |

Options for `search`:

| Option | Meaning |
|---|---|
| `--workers N` | processes for the exhaustive block search (default 4) |
| `--time-limit S` | seconds per seed search (default 1800) |
| `--attempts N` | N independent seed searches in parallel per target; the first success is used (default 1) |
| `--only t:d` | run a single seed target, e.g. `--only 10:16`; block sets are reused from `output/blocks_t*.json` |
| `--block-source published` | search seeds for the published block set instead of the one found by the block search |
| `--fresh` | recompute the block sets even if cached |

## What the search mode does

1. **Blocks** (exhaustive, `cpsets/blocks.py`): for t = 8 under ω = (1 2 3 4 5) and t = 10 under
   ω = (1 2 … 9), list all admissible orbits, build the orbit graph, take the maximum cliques
   (15 and 18 paths), and choose the block set and orientation with the fewest pairs b = 1.
2. **Seeds** (randomised, `cpsets/seeds.py`): for each target d (t = 8: d = 10, 12, 14;
   t = 10: d = 12, 16, 18, 24), search seed orbits under a relabelling of the same order — or of the
   order-3 subgroup for t = 10, d = 16 — with a = 0 wherever the blocks have b = 1.
3. **Verification** (`cpsets/verify.py`): each construction found is checked directly, without the
   symmetry.

The search may find block and seed sets different from the published ones; any set it reports has
passed the same verification. The random choices use fixed seeds, so repeated runs give the same output.

## Results of the reference run (`output/search_results.json`)

| Step | Result | Time |
|---|---|---|
| Blocks, t = 8, ω = (1 2 3 4 5) | 3,456 admissible orbits, 18,432 edges, 48 maximum sets of **15** paths | 27 s |
| Blocks, t = 10, ω = (1 2 … 9) | 5,784 admissible orbits, 192 edges, 192 maximum sets of **18** paths | 2 min |
| Seeds, t = 8, d = 10, 12, 14 | found and verified | under 30 s each |
| Seeds, t = 10, d = 12, 18, 24 | found and verified | 1.5, 3 and 6 min |
| Seeds, t = 10, d = 16 | not found for the block set chosen by the search (4 parallel attempts, 40 min); found and verified for the **published** block set with `--block-source published --attempts 4` | 22 min |

The d = 16 search (six orbit classes under the order-3 subgroup) is the hardest step. To reproduce it:

```bash
python3 run_all.py search --only 10:16 --attempts 4 --time-limit 2400 --block-source published
```

## Package layout (`cpsets/`)

| Module | Contents |
|---|---|
| `f2.py` | Gaussian elimination over F_2 on bit-packed rows (inverse, rank) |
| `paths.py` | adjacency matrices, compatibility, endpoint entries (b, c, a), extension, odd lift |
| `orbits.py` | cyclic relabellings, orbits, conditions (i) and (ii) of the orbit reduction, subgroups |
| `blocks.py` | exhaustive block search: admissible orbits, orbit graph, maximum cliques, orientation choice |
| `seeds.py` | seed search for a given block set |
| `verify.py` | direct verification of a construction |
| `data.py` | the published constructions and the search plan |
| `latex.py` | LaTeX tables |
| `experiments.py` | the 3-cycle obstruction experiment |
