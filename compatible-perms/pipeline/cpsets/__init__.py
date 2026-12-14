"""cpsets: compatible sets of path permutations via Schur-complement extensions.

Notation (as in the paper):
    * A permutation p of {1,...,n} is the Hamiltonian path p(1)-p(2)-...-p(n).
    * p ~ q (compatible): A_p + A_q has full rank n (n even) or rank n-1 (n odd) over F_2.
    * Seeds are denoted pi, blocks rho, relabellings omega; omega^k p relabels every vertex of p.
    * Extension: the seed pi in S_d is extended by translated copies of its block rho in S_t:
          pi || (rho + d) || (rho + d + t) || ...   in dimension d + t*ell.
    * Test of Theorem `thm:family`: for every pair, a*b = 0 and b*c = 0, where
          a = (A^{-1})[last(pi), last(pi')]  for the seed pair,
          b = (B^{-1})[first(rho), first(rho')], c = (B^{-1})[last(rho), last(rho')]  for the block pair.

Modules:
    f2         exact linear algebra over F_2 on bit-packed rows
    paths      adjacency matrices, compatibility, endpoint entries, extensions, lifts
    orbits     cyclic relabellings, orbits, admissible orbits, orbit graph (Section `sec:orbit`)
    blocks     exhaustive search for self-extendable block sets
    seeds      search for seeds matched with a block set
    verify     direct verification of a construction (no symmetry shortcuts)
    data       the published sets (Theorems `thm:fifteen` and `thm:eighteen`)
    latex      LaTeX tables
    experiments  the 3-cycle obstruction experiment
"""
