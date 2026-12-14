# SETA 2026 constructions

Run `python3 verify_seta26.py` from the repository root. The script contains the oriented seed permutations and their corresponding eight-vertex blocks. The key 10 in FAMILIES selects the second construction. Each row pairs one seed with the block appended at every iteration. The verifier checks all 36 unordered pairs in each of the three families with seed dimensions 6, 10, and 12.

The existing Sage scripts and data concern the separate four-coordinate extension search. The archived recurrent-loop report needs reconciliation with the verifier for the transition from dimension 106 to 110.
