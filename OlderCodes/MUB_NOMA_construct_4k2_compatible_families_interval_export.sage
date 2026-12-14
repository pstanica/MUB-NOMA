# ============================================================
# Construct compatible size-9 families in dimensions n = 2 mod 4
# from the explicit n=6 paper seed, and export only the families.
# Sage-safe companion code for the recurrent-certificate section.
# ============================================================
#
# Input:
#   pruned_n6_42_families.txt
#
# Goal:
#   Build a chain
#
#       Gamma_6 -> Gamma_10 -> Gamma_14 -> ... -> Gamma_TARGET
#
#   where every +4 step inserts the new symbols only at the
#   beginning and/or end of each permutation.
#
# Mathematical mechanism:
#   For each compatible pair (pi_i, pi_j), store
#
#       R_ij = E_ij^T (A_{pi_i}+A_{pi_j})^{-1} E_ij,
#
#   a 4x4 endpoint-response matrix over GF(2).
#
#   For two boundary insertion patterns p,q, compatibility after
#   extension is equivalent to invertibility of
#
#       S = W_{p,q} + K_{p,q}^T R_ij K_{p,q}.
#
# Important implementation note:
#   This code NEVER uses the symbol ^.
#   All XOR operations use operator.xor, since Sage preparses ^ as power.
#
# Outputs:
#   - chain_6_to_TARGET.txt
#   - certificates_6_to_TARGET.txt
#   - endpoint_state_summary_6_to_TARGET.csv
#   - checkpoint versions of the same files after every successful step
#
# ============================================================

from sage.all import *
from operator import xor
import ast
import itertools
import hashlib


# ============================================================
# USER PARAMETERS
# ============================================================

# User-editable output interval.  Only dimensions n = 2 mod 4 are exported.
N_MIN = 6
N_MAX = 100

VALID_DIMS_IN_INTERVAL = [n for n in range(int(N_MIN), int(N_MAX) + 1) if n >= 6 and n % 4 == 2]
if not VALID_DIMS_IN_INTERVAL:
    raise ValueError("The requested interval contains no dimensions n >= 6 with n = 2 mod 4.")
TARGET_N = max(VALID_DIMS_IN_INTERVAL)

# Search parameters.  The defaults are deliberately modest and worked for the
# development chain; they may be increased for larger user-selected intervals.
GOOD_SEEDS_TO_KEEP = 1
BEAM_WIDTH = 3
CERTIFICATES_PER_NODE = 2

MAX_BACKTRACK_NODES = 250000

VERIFY_FIRST_SUCCESSFUL_SEED_EXTENSION_DIRECTLY = True

FAMILY_OUTPUT_FILE = f"compatible_size9_families_n2mod4_{N_MIN}_to_{N_MAX}.txt"

# Set True if you also want checkpoint/debug artefacts.
WRITE_CHECKPOINT_FILES = False
CHECKPOINT_CHAIN_FILE = f"checkpoint_chain_6_to_{TARGET_N}.txt"
CHECKPOINT_CERTIFICATE_FILE = f"checkpoint_certificates_6_to_{TARGET_N}.txt"
CHECKPOINT_STATE_SUMMARY_FILE = f"checkpoint_endpoint_state_summary_6_to_{TARGET_N}.csv"


# ============================================================
# BASIC CONSTANTS
# ============================================================

F = GF(2)

PAIR_INDICES = [
    (i, j)
    for i in range(9)
    for j in range(i + 1, 9)
]


# ============================================================
# EXPLICIT n=6 SIZE-9 SEED FROM THE PAPER
# ============================================================

PAPER_N6_FAMILY = [
    [1, 2, 3, 4, 5, 6],
    [5, 6, 1, 2, 4, 3],
    [3, 6, 1, 5, 2, 4],
    [2, 3, 6, 5, 1, 4],
    [2, 5, 4, 6, 1, 3],
    [4, 5, 3, 2, 6, 1],
    [5, 3, 1, 4, 6, 2],
    [5, 2, 6, 3, 4, 1],
    [2, 1, 5, 3, 4, 6],
]


def explicit_paper_seed_items():
    return [{
        "seed_index": 1,
        "raw_representative_index": 1,
        "family": [list(pi) for pi in PAPER_N6_FAMILY],
    }]


# ============================================================
# LEGACY PARSER (unused by default; retained for easy adaptation)
# ============================================================

def parse_pruned_seed_families(filename):
    """
    Parse blocks of the form:

        seed_index=1
        raw_representative_index=1
        [ ... ]
        ...
        [ ... ]        # 9 permutations
        size=9
        ------------------------------------------------------------------------
    """
    seed_items = []

    current_seed_index = None
    current_raw_index = None
    current_family = []

    with open(filename, "r") as f:
        for raw_line in f:
            line = raw_line.strip()

            if not line:
                continue

            if line.startswith("seed_index="):
                current_seed_index = int(line.split("=", 1)[1].strip())
                continue

            if line.startswith("raw_representative_index="):
                current_raw_index = int(line.split("=", 1)[1].strip())
                continue

            if line.startswith("[") and line.endswith("]"):
                pi = ast.literal_eval(line)
                current_family.append([int(x) for x in pi])
                continue

            if line.startswith("size="):
                declared_size = int(line.split("=", 1)[1].strip())

                if declared_size != 9:
                    raise ValueError(
                        f"Expected size=9, found size={declared_size}."
                    )

                if current_seed_index is None:
                    raise ValueError("Missing seed_index before seed block.")

                if current_raw_index is None:
                    raise ValueError(
                        "Missing raw_representative_index before seed block."
                    )

                if len(current_family) != 9:
                    raise ValueError(
                        f"Seed #{current_seed_index}: expected 9 permutations, "
                        f"found {len(current_family)}."
                    )

                seed_items.append({
                    "seed_index": current_seed_index,
                    "raw_representative_index": current_raw_index,
                    "family": current_family,
                })

                current_seed_index = None
                current_raw_index = None
                current_family = []

    if current_family:
        raise ValueError("File ended with an incomplete seed block.")

    print()
    print("=" * 78, flush=True)
    print("Seed-file loading complete", flush=True)
    print("=" * 78, flush=True)
    print(f"Pruned n=6 seed families loaded: {len(seed_items)}", flush=True)
    print(f"Input file: {filename}", flush=True)
    print()

    return seed_items


# ============================================================
# FULL PATH MATRICES FOR INITIALIZATION AND OPTIONAL VERIFICATION
# ============================================================

def path_adjacency_matrix(pi):
    """
    Adjacency matrix over GF(2) for the Hamiltonian path pi.
    """
    n = len(pi)
    A = Matrix(F, n, n)

    for u, v in zip(pi[:-1], pi[1:]):
        u0 = int(u) - 1
        v0 = int(v) - 1

        A[u0, v0] += 1
        A[v0, u0] += 1

    return A


def pair_matrix(pi, sigma):
    """
    Return A_pi + A_sigma over GF(2).
    """
    return path_adjacency_matrix(pi) + path_adjacency_matrix(sigma)


def verify_family_compatibility_directly(family):
    """
    Exact direct rank verification of all 36 pair matrices.
    """
    n = len(family[0])
    bad_pairs = []

    for i, j in PAIR_INDICES:
        C = pair_matrix(family[i], family[j])
        r = C.rank()

        if r != n:
            bad_pairs.append((i, j, r))

    return len(bad_pairs) == 0, bad_pairs


# ============================================================
# BIT-PACKED 4x4 GF(2) MATRICES
# ============================================================
#
# Encoding:
#   bit position 4*r + c stores entry (r,c).
#
# ============================================================

def mat4_from_rows(rows):
    M = 0

    for r, row in enumerate(rows):
        M |= (int(row) & 0xF) << (4 * r)

    return M


def mat4_row(M, r):
    return (int(M) >> (4 * r)) & 0xF


def mat4_get(M, r, c):
    return (int(M) >> (4 * r + c)) & 1


def mat4_set(M, r, c):
    return int(M) | (1 << (4 * r + c))


def mat4_transpose(M):
    T = 0

    for r in range(4):
        for c in range(4):
            if mat4_get(M, r, c):
                T |= 1 << (4 * c + r)

    return T


def parity(x):
    return int(x).bit_count() & 1


def mat4_mul(A, B):
    """
    Matrix product A*B over GF(2), both packed 4x4 matrices.
    """
    BT = mat4_transpose(B)
    C = 0

    for r in range(4):
        row_A = mat4_row(A, r)

        for c in range(4):
            col_B = mat4_row(BT, c)

            if parity(row_A & col_B):
                C |= 1 << (4 * r + c)

    return C


def mat4_inverse_by_elimination(A):
    """
    Inverse of a packed 4x4 GF(2) matrix.
    Return None if singular.
    """
    rows = []

    for r in range(4):
        left = mat4_row(A, r)
        right = 1 << r
        rows.append(left | (right << 4))

    for col in range(4):
        pivot = None

        for r in range(col, 4):
            if (rows[r] >> col) & 1:
                pivot = r
                break

        if pivot is None:
            return None

        if pivot != col:
            rows[col], rows[pivot] = rows[pivot], rows[col]

        for r in range(4):
            if r != col and ((rows[r] >> col) & 1):
                rows[r] = xor(rows[r], rows[col])

    inverse_rows = [
        (rows[r] >> 4) & 0xF
        for r in range(4)
    ]

    return mat4_from_rows(inverse_rows)


def sage_4x4_to_bits(M):
    """
    Convert a Sage 4x4 GF(2) matrix to packed form.
    """
    out = 0

    for r in range(4):
        for c in range(4):
            if int(M[r, c]) == 1:
                out |= 1 << (4 * r + c)

    return out


# ============================================================
# PRECOMPUTE INVERSES OF ALL 4x4 BINARY MATRICES
# ============================================================

INV4 = None


def initialize_inv4_table():
    """
    Build a lookup table:
        INV4[M] = inverse matrix in packed form, or -1 if singular.

    The number of invertible 4x4 matrices over GF(2) is 20160.
    """
    global INV4

    print()
    print("=" * 78, flush=True)
    print("Precomputing inverses of all 4 x 4 GF(2) matrices", flush=True)
    print("=" * 78, flush=True)

    table = [-1] * (1 << 16)
    invertible_count = 0

    for M in range(1 << 16):
        inv = mat4_inverse_by_elimination(M)

        if inv is not None:
            table[M] = inv
            invertible_count += 1

        if M > 0 and M % 8192 == 0:
            print(
                f"  completed {M}/{1 << 16} matrices",
                flush=True
            )

    print(
        f"Invertibility table complete: {invertible_count} matrices are invertible.",
        flush=True
    )

    if invertible_count != 20160:
        raise RuntimeError(
            f"Unexpected count {invertible_count}; expected 20160."
        )

    INV4 = table
    print()


def mat4_is_invertible(M):
    return INV4[int(M)] != -1


def mat4_inverse_lookup(M):
    inv = INV4[int(M)]

    if inv == -1:
        return None

    return inv


# ============================================================
# ENDPOINT-RESPONSE STATES
# ============================================================

def endpoint_response_state_bits(pi, sigma):
    """
    Compute
        R = E^T (A_pi + A_sigma)^(-1) E
    and return it in packed 4x4 form.

    Endpoint order:
        [pi_left, pi_right, sigma_left, sigma_right].
    """
    n = len(pi)
    C = pair_matrix(pi, sigma)

    if C.rank() != n:
        raise ValueError("Pair matrix singular; endpoint state undefined.")

    Cinv = C.inverse()

    endpoints = [
        int(pi[0]) - 1,
        int(pi[-1]) - 1,
        int(sigma[0]) - 1,
        int(sigma[-1]) - 1,
    ]

    E = Matrix(F, n, 4)

    for col, vertex in enumerate(endpoints):
        E[vertex, col] = 1

    R = E.transpose() * Cinv * E
    return sage_4x4_to_bits(R)


def compute_family_state_directly(family):
    """
    Return:
        Rmap[(i,j)] = packed endpoint-response state.
    """
    Rmap = {}

    for i, j in PAIR_INDICES:
        Rmap[(i, j)] = endpoint_response_state_bits(
            family[i],
            family[j]
        )

    return Rmap


# ============================================================
# BOUNDARY INSERTION PATTERNS
# ============================================================

def generate_boundary_patterns():
    """
    A boundary pattern is (L,R), where L and R partition {0,1,2,3}.

    The labels 0,1,2,3 later become n+1,n+2,n+3,n+4.
    """
    patterns = []

    for perm in itertools.permutations([0, 1, 2, 3]):
        for cut in range(5):
            L = tuple(perm[:cut])
            R = tuple(perm[cut:])
            patterns.append((L, R))

    return patterns


PATTERNS = generate_boundary_patterns()
NUM_PATTERNS = len(PATTERNS)

if NUM_PATTERNS != 120:
    raise RuntimeError("Expected exactly 120 boundary patterns.")


PATTERN_TO_ID = {
    pattern: idx
    for idx, pattern in enumerate(PATTERNS)
}


# Simultaneous relabeling of the four new symbols lets us restrict
# permutation 0 to one canonical representative for each split size.
CANONICAL_ROOT_PATTERN_IDS = []

for cut in range(5):
    canonical_pattern = (
        tuple(range(cut)),
        tuple(range(cut, 4))
    )
    CANONICAL_ROOT_PATTERN_IDS.append(
        PATTERN_TO_ID[canonical_pattern]
    )


def pattern_G_bits(pattern):
    """
    Packed adjacency matrix on the four new symbols.
    """
    L, R = pattern
    G = 0

    for word in (L, R):
        for u, v in zip(word[:-1], word[1:]):
            G = mat4_set(G, u, v)
            G = mat4_set(G, v, u)

    return G


def pattern_H_rows(pattern):
    """
    Two attachment rows:
      - old left endpoint;
      - old right endpoint.
    """
    L, R = pattern

    h_left = 0
    h_right = 0

    if len(L) > 0:
        h_left |= 1 << L[-1]

    if len(R) > 0:
        h_right |= 1 << R[0]

    return h_left, h_right


PATTERN_G = []
PATTERN_H = []

for pattern in PATTERNS:
    PATTERN_G.append(pattern_G_bits(pattern))
    PATTERN_H.append(pattern_H_rows(pattern))


def build_K_bits(pattern_left_id, pattern_right_id):
    h0, h1 = PATTERN_H[int(pattern_left_id)]
    h2, h3 = PATTERN_H[int(pattern_right_id)]

    return mat4_from_rows([h0, h1, h2, h3])


def extended_endpoint_coordinates(pattern_left_id, pattern_right_id):
    """
    Coordinates of the four new endpoints in the 8-coordinate basis

        [old_pi_left, old_pi_right,
         old_sigma_left, old_sigma_right,
         new_0, new_1, new_2, new_3].
    """
    L1, R1 = PATTERNS[int(pattern_left_id)]
    L2, R2 = PATTERNS[int(pattern_right_id)]

    coords = []

    # pi left endpoint
    if len(L1) > 0:
        coords.append(4 + L1[0])
    else:
        coords.append(0)

    # pi right endpoint
    if len(R1) > 0:
        coords.append(4 + R1[-1])
    else:
        coords.append(1)

    # sigma left endpoint
    if len(L2) > 0:
        coords.append(4 + L2[0])
    else:
        coords.append(2)

    # sigma right endpoint
    if len(R2) > 0:
        coords.append(4 + R2[-1])
    else:
        coords.append(3)

    return tuple(coords)


W_TABLE = [[0 for _ in range(NUM_PATTERNS)] for _ in range(NUM_PATTERNS)]
K_TABLE = [[0 for _ in range(NUM_PATTERNS)] for _ in range(NUM_PATTERNS)]
KT_TABLE = [[0 for _ in range(NUM_PATTERNS)] for _ in range(NUM_PATTERNS)]
COORD_TABLE = [[None for _ in range(NUM_PATTERNS)] for _ in range(NUM_PATTERNS)]

for p in range(NUM_PATTERNS):
    for q in range(NUM_PATTERNS):
        W = xor(PATTERN_G[p], PATTERN_G[q])
        K = build_K_bits(p, q)
        KT = mat4_transpose(K)
        coords = extended_endpoint_coordinates(p, q)

        W_TABLE[p][q] = W
        K_TABLE[p][q] = K
        KT_TABLE[p][q] = KT
        COORD_TABLE[p][q] = coords


def apply_pattern_to_permutation(pi, pattern_id):
    """
    Apply one boundary insertion pattern to a concrete permutation pi.
    """
    n = len(pi)
    L, R = PATTERNS[int(pattern_id)]

    actual_L = [n + x + 1 for x in L]
    actual_R = [n + x + 1 for x in R]

    return actual_L + list(pi) + actual_R


def pattern_as_actual_symbols(pattern_id, n):
    L, R = PATTERNS[int(pattern_id)]

    actual_L = [n + x + 1 for x in L]
    actual_R = [n + x + 1 for x in R]

    return actual_L, actual_R


# ============================================================
# SCHUR TEST AND ENDPOINT-STATE TRANSITION
# ============================================================

def schur_matrix_bits(R, p, q):
    """
    S = W + K^T R K.
    """
    W = W_TABLE[p][q]
    K = K_TABLE[p][q]
    KT = KT_TABLE[p][q]

    RK = mat4_mul(R, K)
    KTRK = mat4_mul(KT, RK)

    return xor(W, KTRK)


def pair_extension_is_valid(R, p, q):
    S = schur_matrix_bits(R, p, q)
    return mat4_is_invertible(S)


def block8_entry(T11, T12, T21, T22, row, col):
    if row < 4 and col < 4:
        return mat4_get(T11, row, col)

    if row < 4 and col >= 4:
        return mat4_get(T12, row, col - 4)

    if row >= 4 and col < 4:
        return mat4_get(T21, row - 4, col)

    return mat4_get(T22, row - 4, col - 4)


def pair_transition_state(R, p, q):
    """
    Compute the new 4x4 endpoint-response state after applying patterns p,q.

    Return None if the pair extension is invalid.
    """
    W = W_TABLE[p][q]
    K = K_TABLE[p][q]
    KT = KT_TABLE[p][q]
    coords = COORD_TABLE[p][q]

    RK = mat4_mul(R, K)
    S = xor(W, mat4_mul(KT, RK))

    Sinv = mat4_inverse_lookup(S)

    if Sinv is None:
        return None

    KTR = mat4_mul(KT, R)

    T12 = mat4_mul(RK, Sinv)
    T21 = mat4_mul(Sinv, KTR)
    T11 = xor(R, mat4_mul(T12, KTR))
    T22 = Sinv

    Rnext = 0

    for r_new, row8 in enumerate(coords):
        for c_new, col8 in enumerate(coords):
            value = block8_entry(
                T11, T12, T21, T22,
                row8, col8
            )

            if value:
                Rnext |= 1 << (4 * r_new + c_new)

    return Rnext


# ============================================================
# BOOLEAN RELATION TABLES FOR CSP SEARCH
# ============================================================

RELATION_TABLE_CACHE = {}


def build_relation_table(R):
    """
    For one pair-state R, build:

        rows[p] = bitset of all q with valid(R,p,q);
        cols[q] = bitset of all p with valid(R,p,q).

    Only Boolean validity is cached.
    """
    if R in RELATION_TABLE_CACHE:
        return RELATION_TABLE_CACHE[R]

    rows = [0 for _ in range(NUM_PATTERNS)]
    cols = [0 for _ in range(NUM_PATTERNS)]

    quad_cache = {}

    for p in range(NUM_PATTERNS):
        row_bits = 0

        for q in range(NUM_PATTERNS):
            W = W_TABLE[p][q]
            K = K_TABLE[p][q]
            KT = KT_TABLE[p][q]

            if K not in quad_cache:
                RK = mat4_mul(R, K)
                quad_cache[K] = mat4_mul(KT, RK)

            S = xor(W, quad_cache[K])

            if mat4_is_invertible(S):
                row_bits |= 1 << q
                cols[q] |= 1 << p

        rows[p] = row_bits

    edge_count = sum(int(row).bit_count() for row in rows)

    RELATION_TABLE_CACHE[R] = (rows, cols, edge_count)
    return RELATION_TABLE_CACHE[R]


def precompute_relation_tables_for_family_state(Rmap):
    distinct_states = sorted(set(Rmap.values()))
    new_states = [
        R for R in distinct_states
        if R not in RELATION_TABLE_CACHE
    ]

    print(
        f"    Relation tables needed: {len(distinct_states)} distinct states; "
        f"{len(new_states)} new.",
        flush=True
    )

    for idx, R in enumerate(new_states, start=1):
        build_relation_table(R)
        print(
            f"      built new relation table {idx}/{len(new_states)}",
            flush=True
        )


def relation_rows_cols(R):
    rows, cols, edge_count = build_relation_table(R)
    return rows, cols


def relation_edge_count(R):
    rows, cols, edge_count = build_relation_table(R)
    return edge_count


# ============================================================
# CSP SEARCH FOR A 9-PATTERN EXTENSION CERTIFICATE
# ============================================================

def all_pattern_bits():
    return (1 << NUM_PATTERNS) - 1


def iter_bitset(bits):
    bits = int(bits)

    while bits:
        lsb = bits & (-bits)
        idx = lsb.bit_length() - 1
        yield idx
        bits -= lsb


def bit_count(bits):
    return int(bits).bit_count()


def allowed_neighbor_patterns(R, fixed_pattern, fixed_is_left):
    rows, cols = relation_rows_cols(R)

    if fixed_is_left:
        return rows[int(fixed_pattern)]

    return cols[int(fixed_pattern)]


def compute_next_family_state(Rmap, assignments):
    next_Rmap = {}

    for i, j in PAIR_INDICES:
        R = Rmap[(i, j)]
        p = int(assignments[i])
        q = int(assignments[j])

        Rnext = pair_transition_state(R, p, q)

        if Rnext is None:
            raise RuntimeError(
                f"Internal error: pair {(i,j)} failed after CSP completion."
            )

        next_Rmap[(i, j)] = Rnext

    return next_Rmap


def candidate_score(var, pattern_id, domains, assignments, Rmap):
    """
    Greedy score: prefer patterns that leave more choices for unassigned neighbors.
    """
    score = 0

    for other in range(9):
        if other == var:
            continue

        if assignments[other] is not None:
            continue

        if var < other:
            R = Rmap[(var, other)]
            allowed = allowed_neighbor_patterns(
                R,
                pattern_id,
                fixed_is_left=True
            )
        else:
            R = Rmap[(other, var)]
            allowed = allowed_neighbor_patterns(
                R,
                pattern_id,
                fixed_is_left=False
            )

        score += bit_count(domains[other] & allowed)

    return score


def find_extension_certificates(
    Rmap,
    max_solutions=CERTIFICATES_PER_NODE
):
    """
    Search for boundary-pattern assignments
        (p_0,...,p_8)
    preserving all 36 compatibility constraints.
    """
    precompute_relation_tables_for_family_state(Rmap)

    solutions = []
    stats = {
        "nodes": 0,
        "root_patterns_tried": 0,
    }

    def recurse(domains, assignments, num_assigned):
        if len(solutions) >= max_solutions:
            return

        stats["nodes"] += 1

        if stats["nodes"] > MAX_BACKTRACK_NODES:
            return

        if num_assigned == 9:
            cert = tuple(int(x) for x in assignments)
            next_Rmap = compute_next_family_state(Rmap, cert)
            solutions.append((cert, next_Rmap))
            return

        best_var = None
        best_size = None

        for var in range(9):
            if assignments[var] is None:
                size = bit_count(domains[var])

                if best_size is None or size < best_size:
                    best_size = size
                    best_var = var

        if best_var is None:
            return

        candidate_patterns = list(iter_bitset(domains[best_var]))

        candidate_patterns.sort(
            key=lambda p: candidate_score(
                best_var,
                p,
                domains,
                assignments,
                Rmap
            ),
            reverse=True
        )

        for pattern_id in candidate_patterns:
            new_domains = list(domains)
            new_assignments = list(assignments)

            new_assignments[best_var] = pattern_id
            new_domains[best_var] = 1 << pattern_id

            consistent = True

            for other in range(9):
                if other == best_var:
                    continue

                if new_assignments[other] is not None:
                    continue

                if best_var < other:
                    R = Rmap[(best_var, other)]
                    allowed = allowed_neighbor_patterns(
                        R,
                        pattern_id,
                        fixed_is_left=True
                    )
                else:
                    R = Rmap[(other, best_var)]
                    allowed = allowed_neighbor_patterns(
                        R,
                        pattern_id,
                        fixed_is_left=False
                    )

                new_domains[other] &= allowed

                if new_domains[other] == 0:
                    consistent = False
                    break

            if consistent:
                recurse(
                    new_domains,
                    new_assignments,
                    num_assigned + 1
                )

            if len(solutions) >= max_solutions:
                return

    # Symmetry-reduced roots for permutation 0.
    for root_pattern in CANONICAL_ROOT_PATTERN_IDS:
        if len(solutions) >= max_solutions:
            break

        stats["root_patterns_tried"] += 1

        domains = [all_pattern_bits() for _ in range(9)]
        assignments = [None for _ in range(9)]

        assignments[0] = root_pattern
        domains[0] = 1 << root_pattern

        consistent = True

        for other in range(1, 9):
            R = Rmap[(0, other)]
            allowed = allowed_neighbor_patterns(
                R,
                root_pattern,
                fixed_is_left=True
            )

            domains[other] &= allowed

            if domains[other] == 0:
                consistent = False
                break

        if consistent:
            recurse(domains, assignments, 1)

    return solutions, stats


# ============================================================
# STATE SUMMARIES AND SCORES
# ============================================================

def family_state_signature(Rmap):
    return tuple(Rmap[pair] for pair in PAIR_INDICES)


def state_digest(Rmap):
    raw = repr(family_state_signature(Rmap)).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()[:16]


def state_summary(Rmap):
    return {
        "distinct_pair_states": len(set(Rmap.values())),
        "digest": state_digest(Rmap),
    }


def flexibility_score(Rmap):
    """
    Beam ranking:
      - maximize the worst pair-state relation size;
      - then maximize total relation size;
      - then prefer fewer distinct pair states.
    """
    edge_counts = [
        relation_edge_count(Rmap[pair])
        for pair in PAIR_INDICES
    ]

    return (
        min(edge_counts),
        sum(edge_counts),
        -len(set(Rmap.values())),
    )


# ============================================================
# DIRECT VALIDATION OF THE FIRST FOUND SEED EXTENSION
# ============================================================

def validate_seed_extension_directly(family, certificate, next_Rmap):
    """
    For the first successful n=6 -> n=10 certificate:
      1. build the explicit n=10 family;
      2. directly verify compatibility;
      3. recompute endpoint states directly;
      4. compare with Schur-updated next_Rmap.
    """
    extended_family = [
        apply_pattern_to_permutation(family[i], certificate[i])
        for i in range(9)
    ]

    compatible, bad_pairs = verify_family_compatibility_directly(
        extended_family
    )

    if not compatible:
        raise RuntimeError(
            f"Direct n=10 compatibility verification failed: {bad_pairs}"
        )

    direct_Rmap = compute_family_state_directly(extended_family)

    if direct_Rmap != next_Rmap:
        raise RuntimeError(
            "Endpoint-state transition mismatch between direct recomputation "
            "and Schur update."
        )

    print(
        "  Direct n=10 validation: PASSED "
        "(compatibility and endpoint-state update agree).",
        flush=True
    )


# ============================================================
# SEED SELECTION
# ============================================================

def select_initial_seeds(seed_items):
    viable = []
    direct_validation_done = False

    print()
    print("=" * 78, flush=True)
    print("Searching for boundary-extendable n=6 seeds", flush=True)
    print("=" * 78, flush=True)
    print()

    for item in seed_items:
        seed_index = item["seed_index"]
        raw_index = item["raw_representative_index"]
        family = item["family"]

        print(
            f"Seed #{seed_index} "
            f"(raw representative block #{raw_index}):",
            flush=True
        )

        compatible, bad_pairs = verify_family_compatibility_directly(family)

        if not compatible:
            print("  Compatibility: FAILED; skipped.", flush=True)
            continue

        print("  Compatibility: PASSED.", flush=True)

        Rmap = compute_family_state_directly(family)

        certs, stats = find_extension_certificates(
            Rmap,
            max_solutions=1
        )

        if not certs:
            print(
                f"  Boundary extension: none found within cutoff "
                f"(nodes={stats['nodes']}).",
                flush=True
            )
            continue

        certificate, next_Rmap = certs[0]

        print(
            f"  Boundary extension: FOUND "
            f"(nodes={stats['nodes']}).",
            flush=True
        )

        if (
            VERIFY_FIRST_SUCCESSFUL_SEED_EXTENSION_DIRECTLY
            and not direct_validation_done
        ):
            validate_seed_extension_directly(
                family,
                certificate,
                next_Rmap
            )
            direct_validation_done = True

        score = flexibility_score(Rmap)
        summary = state_summary(Rmap)

        viable.append({
            "seed_index": seed_index,
            "raw_representative_index": raw_index,
            "family": family,
            "Rmap": Rmap,
            "score": score,
        })

        print(
            f"  Retained. Distinct pair states="
            f"{summary['distinct_pair_states']}, "
            f"digest={summary['digest']}.",
            flush=True
        )
        print()

        if len(viable) >= GOOD_SEEDS_TO_KEEP:
            break

    viable.sort(key=lambda entry: entry["score"], reverse=True)

    print()
    print(f"Viable seeds retained: {len(viable)}", flush=True)
    print()

    return viable


# ============================================================
# CHAIN NODE OPERATIONS
# ============================================================

def make_initial_node(seed_entry):
    summary = state_summary(seed_entry["Rmap"])

    return {
        "n": 6,
        "family": seed_entry["family"],
        "Rmap": seed_entry["Rmap"],
        "seed_index": seed_entry["seed_index"],
        "raw_representative_index": seed_entry["raw_representative_index"],
        "families": [(6, seed_entry["family"])],
        "certificates": [],
        "state_summaries": [(6, summary)],
        "score": seed_entry["score"],
    }


def extend_node(node, certificate, next_Rmap):
    n = node["n"]

    next_family = [
        apply_pattern_to_permutation(
            node["family"][i],
            certificate[i]
        )
        for i in range(9)
    ]

    next_n = n + 4
    next_summary = state_summary(next_Rmap)
    next_score = flexibility_score(next_Rmap)

    certificate_record = {
        "from_n": n,
        "to_n": next_n,
        "patterns": tuple(int(x) for x in certificate),
    }

    return {
        "n": next_n,
        "family": next_family,
        "Rmap": next_Rmap,
        "seed_index": node["seed_index"],
        "raw_representative_index": node["raw_representative_index"],
        "families": node["families"] + [(next_n, next_family)],
        "certificates": node["certificates"] + [certificate_record],
        "state_summaries": node["state_summaries"] + [(next_n, next_summary)],
        "score": next_score,
    }


# ============================================================
# OUTPUT SAVING
# ============================================================

def save_chain_file(node, filename):
    with open(filename, "w") as f:
        for n, family in node["families"]:
            f.write(f"dimension={n}\n")

            for pi in family:
                f.write(str(pi) + "\n")

            f.write("\n")


def save_certificate_file(node, filename):
    with open(filename, "w") as f:
        f.write("Boundary +4 insertion certificates\n")
        f.write("=" * 72 + "\n\n")

        f.write(f"Initial seed index: {node['seed_index']}\n")
        f.write(
            f"Raw representative block index: "
            f"{node['raw_representative_index']}\n\n"
        )

        for record in node["certificates"]:
            n = record["from_n"]
            next_n = record["to_n"]
            patterns = record["patterns"]

            f.write(f"n = {n} -> n = {next_n}\n")

            for i, pattern_id in enumerate(patterns):
                front, back = pattern_as_actual_symbols(pattern_id, n)

                f.write(
                    f"  permutation {i}: "
                    f"front={front}, back={back}, "
                    f"pattern_id={pattern_id}\n"
                )

            f.write("\n")


def save_state_summary_file(node, filename):
    with open(filename, "w") as f:
        f.write("n,distinct_pair_endpoint_states,state_digest\n")

        for n, summary in node["state_summaries"]:
            f.write(
                f"{n},"
                f"{summary['distinct_pair_states']},"
                f"{summary['digest']}\n"
            )


def save_all_outputs(node, chain_file, cert_file, state_file):
    save_chain_file(node, chain_file)
    save_certificate_file(node, cert_file)
    save_state_summary_file(node, state_file)


# ============================================================
# BEAM SEARCH FOR THE CHAIN
# ============================================================

def construct_chain(initial_seed_entries):
    frontier = [
        make_initial_node(entry)
        for entry in initial_seed_entries
    ]

    print()
    print("=" * 78, flush=True)
    print(f"Boundary +4 chain search up to n = {TARGET_N}", flush=True)
    print("=" * 78, flush=True)
    print()

    while frontier:
        current_n = frontier[0]["n"]

        if current_n >= TARGET_N:
            break

        next_candidates = []

        for node in frontier:
            print(
                f"Extending active node at n = {node['n']}...",
                flush=True
            )

            certs, stats = find_extension_certificates(
                node["Rmap"],
                max_solutions=CERTIFICATES_PER_NODE
            )

            if not certs:
                print(
                    f"  No certificate found within cutoff "
                    f"(nodes={stats['nodes']}).",
                    flush=True
                )
                continue

            print(
                f"  Certificates found: {len(certs)} "
                f"(nodes={stats['nodes']}).",
                flush=True
            )

            for certificate, next_Rmap in certs:
                child = extend_node(
                    node,
                    certificate,
                    next_Rmap
                )
                next_candidates.append(child)

        if not next_candidates:
            print()
            print(
                f"Search stopped at n = {current_n}: "
                "all active beam nodes failed.",
                flush=True
            )
            print()
            return None

        next_candidates.sort(
            key=lambda entry: entry["score"],
            reverse=True
        )

        frontier = next_candidates[:BEAM_WIDTH]

        best = frontier[0]
        latest_summary = best["state_summaries"][-1][1]

        print(
            f"n = {best['n']}: extension FOUND. "
            f"Distinct pair states="
            f"{latest_summary['distinct_pair_states']}; "
            f"digest={latest_summary['digest']}.",
            flush=True
        )

        if WRITE_CHECKPOINT_FILES:
            save_all_outputs(
                best,
                CHECKPOINT_CHAIN_FILE,
                CHECKPOINT_CERTIFICATE_FILE,
                CHECKPOINT_STATE_SUMMARY_FILE
            )
            print(
                "  Checkpoint saved.",
                flush=True
            )
        print()

    successful = [
        node for node in frontier
        if node["n"] >= TARGET_N
    ]

    if not successful:
        return None

    successful.sort(
        key=lambda entry: entry["score"],
        reverse=True
    )

    return successful[0]







# ============================================================
# EXPORT ONLY THE REQUESTED COMPATIBLE FAMILIES
# ============================================================

def verify_requested_families_directly(node):
    requested = set(int(n) for n in VALID_DIMS_IN_INTERVAL)
    failures = []
    checked = 0
    for n, family in node["families"]:
        if int(n) not in requested:
            continue
        ok, bad_pairs = verify_family_compatibility_directly(family)
        checked += 1
        if not ok:
            failures.append((int(n), bad_pairs))
    if failures:
        raise RuntimeError(f"Direct compatibility verification failed: {failures}")
    return checked


def save_requested_families_only(node, filename):
    requested = set(int(n) for n in VALID_DIMS_IN_INTERVAL)
    with open(filename, "w") as f:
        f.write("Compatible path-permutation families of size 9\n")
        f.write("Dimensions n = 2 mod 4 in the user-selected interval\n")
        f.write("=" * 78 + "\n\n")
        f.write(f"N_MIN={N_MIN}\n")
        f.write(f"N_MAX={N_MAX}\n")
        f.write(f"dimensions_exported={VALID_DIMS_IN_INTERVAL}\n\n")
        for n, family in node["families"]:
            if int(n) not in requested:
                continue
            f.write(f"dimension={int(n)}\n")
            f.write(f"size={len(family)}\n")
            for pi in family:
                f.write(str(tuple(int(x) for x in pi)) + "\n")
            f.write("\n")


def main():
    print()
    print("=" * 78)
    print("Constructing compatible size-9 families for n = 2 mod 4")
    print("=" * 78)
    print(f"Requested interval: [{N_MIN}, {N_MAX}]")
    print(f"Dimensions to export: {VALID_DIMS_IN_INTERVAL}")
    print(f"Search target dimension: {TARGET_N}")
    print()

    initialize_inv4_table()

    seed_items = explicit_paper_seed_items()
    viable = select_initial_seeds(seed_items)
    if not viable:
        raise RuntimeError("The explicit paper seed did not produce an initial +4 certificate within the current search budget.")

    node = construct_chain(viable)
    if node is None:
        raise RuntimeError(
            "The search did not reach the requested target dimension. "
            "Increase BEAM_WIDTH, CERTIFICATES_PER_NODE, or MAX_BACKTRACK_NODES."
        )

    checked = verify_requested_families_directly(node)
    save_requested_families_only(node, FAMILY_OUTPUT_FILE)

    print()
    print("=" * 78)
    print("Construction/export complete")
    print("=" * 78)
    print(f"Reached dimension: {node['n']}")
    print(f"Directly verified exported families: {checked}")
    print(f"Families written to: {FAMILY_OUTPUT_FILE}")
    print()


if __name__ == "__main__":
    main()
