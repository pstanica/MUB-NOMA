#!/usr/bin/env sage
# -*- coding: utf-8 -*-

"""
Deterministic verifier for the finite recurrent-loop certificate used in the
n = 2 mod 4 theorem.

Input expected in the working directory:
    edge_state_graphs_6_to_1002.txt

This file is the endpoint-state record produced by the finite certified chain.
The verifier extracts the saved endpoint state at n=106, applies the five
paper-displayed entry certificates to reach n=126, then applies the two loop
certificates

    126 -> 130 -> 134

and checks that the final global endpoint state equals the n=126 state exactly.
It also replays the same two-step loop once more, as a transparent sanity check.

The core verification is exact packed 4x4 GF(2) arithmetic implementing the
Schur-complement transition from the paper.
"""

from sage.all import *
from operator import xor
import ast
import itertools
from pathlib import Path

# =============================================================================
# USER PARAMETERS
# =============================================================================

EDGE_GRAPH_FILE = Path("edge_state_graphs_6_to_1002.txt")
REPORT_FILE = Path("verify_4k2_recurrent_loop_certificate_report.txt")
LOOP_STATE_PACKED_FILE = Path("loop_state_R126_packed_edge_colours.txt")

START_DIMENSION = 106

# Entry certificates displayed in the paper: 106 -> 126.
ENTRY_CERTIFICATES = [
    (106, 110, (0, 11, 85, 51, 35, 33, 77, 96, 66)),
    (110, 114, (0, 71, 11, 65, 86, 19, 37, 77, 63)),
    (114, 118, (1, 20, 110, 13, 102, 86, 58, 83, 98)),
    (118, 122, (1, 41, 23, 3, 58, 43, 103, 81, 78)),
    (122, 126, (1, 98, 78, 3, 57, 96, 102, 81, 23)),
]

# Repeatable loop certificates: 126 -> 130 -> 134 = 126.
LOOP_CERTIFICATES = [
    (126, 130, (1, 41, 21, 3, 57, 43, 102, 81, 76)),
    (130, 134, (1, 98, 78, 3, 57, 96, 102, 81, 23)),
]

# =============================================================================
# BASIC CONSTANTS
# =============================================================================

F = GF(2)
NUM_GRAPH_VERTICES = 9
PAIR_INDICES = tuple((i, j) for i in range(NUM_GRAPH_VERTICES) for j in range(i + 1, NUM_GRAPH_VERTICES))
GLOBAL_EDGE_ORDER = PAIR_INDICES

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

def normalize_edge(edge):
    a, b = edge
    return (min(int(a), int(b)), max(int(a), int(b)))


def endpoint_state_packed_from_triple(a, b, d):
    """
    Packed 4x4 endpoint-response state determined by tau=(a,b,d).

        [ 0   a   b   1+a+b ]
        [ a   0   d   1+a+d ]
        [ b   d   0   1+b+d ]
        [ 1+a+b 1+a+d 1+b+d 0 ]

    All arithmetic is over F_2.
    """
    a = int(a) & 1
    b = int(b) & 1
    d = int(d) & 1
    c = 1 ^ a ^ b
    e = 1 ^ a ^ d
    f = 1 ^ b ^ d

    rows = [
        (0 << 0) | (a << 1) | (b << 2) | (c << 3),
        (a << 0) | (0 << 1) | (d << 2) | (e << 3),
        (b << 0) | (d << 1) | (0 << 2) | (f << 3),
        (c << 0) | (e << 1) | (f << 2) | (0 << 3),
    ]
    return mat4_from_rows(rows)


def triple_from_endpoint_state_packed(R):
    """
    Recover tau=(a,b,d) and verify that R lies in the expected 8-state class.
    """
    a = mat4_get(R, 0, 1)
    b = mat4_get(R, 0, 2)
    d = mat4_get(R, 1, 2)
    predicted = endpoint_state_packed_from_triple(a, b, d)
    if int(predicted) != int(R):
        raise ValueError(
            "Encountered packed endpoint state outside the expected 8-element class."
        )
    return (int(a), int(b), int(d))


def triple_to_label(triple):
    a, b, d = (int(x) for x in triple)
    if a not in (0, 1) or b not in (0, 1) or d not in (0, 1):
        raise ValueError(f"Nonbinary endpoint-state triple: {triple}")
    return 4 * a + 2 * b + d


def label_to_bits(label):
    return f"{(int(label) >> 2) & 1}{(int(label) >> 1) & 1}{int(label) & 1}"


def format_mapping(mapping):
    return "{" + ", ".join(f"{i}->{mapping[i]}" for i in range(len(mapping))) + "}"


# ============================================================
# SAVED ENDPOINT-GRAPH PARSER
# ============================================================

def parse_edge_state_graphs(filename):
    """
    Parse blocks of the form

        dimension=6
        (0, 1): (1, 0, 1)
        ...

    and convert each complete edge-labelled K9 record into an Rmap whose
    values are packed 4x4 endpoint-response matrices.
    """
    records = []
    current_n = None
    current_edges = {}

    with open(filename, "r") as f:
        for raw_line in f:
            line = raw_line.strip()

            if not line:
                if current_n is not None and current_edges:
                    records.append({
                        "n": int(current_n),
                        "edges": current_edges,
                    })
                    current_n = None
                    current_edges = {}
                continue

            if line.startswith("dimension="):
                if current_n is not None and current_edges:
                    records.append({
                        "n": int(current_n),
                        "edges": current_edges,
                    })
                current_n = int(line.split("=", 1)[1].strip())
                current_edges = {}
                continue

            if current_n is not None and ":" in line:
                left, right = line.split(":", 1)
                pair = normalize_edge(ast.literal_eval(left.strip()))
                triple = tuple(int(x) for x in ast.literal_eval(right.strip()))
                if len(pair) != 2 or len(triple) != 3:
                    raise ValueError(f"Malformed endpoint graph line: {line}")
                current_edges[pair] = triple

    if current_n is not None and current_edges:
        records.append({
            "n": int(current_n),
            "edges": current_edges,
        })

    if not records:
        raise ValueError(f"No endpoint-state graph records parsed from {filename}")

    expected_edges = set(GLOBAL_EDGE_ORDER)
    for idx, rec in enumerate(records):
        actual_edges = set(rec["edges"].keys())
        if actual_edges != expected_edges:
            raise ValueError(
                f"Graph record #{idx} at n={rec['n']} has an incorrect edge set: "
                f"missing={sorted(expected_edges-actual_edges)}, "
                f"extra={sorted(actual_edges-expected_edges)}"
            )

    return records


def record_to_Rmap(record):
    Rmap = {}
    for pair in PAIR_INDICES:
        triple = record["edges"][pair]
        Rmap[pair] = endpoint_state_packed_from_triple(*triple)
    return Rmap

# =============================================================================
# CERTIFICATE-STEP VERIFICATION
# =============================================================================

def apply_certificate_step(Rmap, from_n, to_n, patterns):
    if len(patterns) != NUM_GRAPH_VERTICES:
        raise ValueError(f"Expected 9 pattern identifiers, found {len(patterns)}")
    next_Rmap = {}
    failed_pairs = []
    for i, j in PAIR_INDICES:
        R = Rmap[(i, j)]
        p = int(patterns[i])
        q = int(patterns[j])
        Rnext = pair_transition_state(R, p, q)
        if Rnext is None:
            failed_pairs.append((int(i), int(j), p, q))
        else:
            next_Rmap[(i, j)] = int(Rnext)
    if failed_pairs:
        raise RuntimeError(
            f"Certificate {from_n}->{to_n} failed Schur nonsingularity for pairs: {failed_pairs}"
        )
    if len(next_Rmap) != len(PAIR_INDICES):
        raise RuntimeError("Internal error: incomplete next endpoint state.")
    return next_Rmap


def apply_certificate_sequence(Rmap, sequence):
    current = dict(Rmap)
    audit = []
    for from_n, to_n, patterns in sequence:
        current = apply_certificate_step(current, from_n, to_n, patterns)
        audit.append({
            "from_n": int(from_n),
            "to_n": int(to_n),
            "patterns": tuple(int(x) for x in patterns),
            "pair_schur_tests": len(PAIR_INDICES),
        })
    return current, audit


def rmap_equal(A, B):
    return all(int(A[pair]) == int(B[pair]) for pair in PAIR_INDICES)


def state_difference_list(A, B):
    diffs = []
    for pair in PAIR_INDICES:
        if int(A[pair]) != int(B[pair]):
            diffs.append((pair, int(A[pair]), int(B[pair])))
    return diffs


def write_packed_state(Rmap, filename):
    with open(filename, "w") as f:
        f.write("Packed full 4x4 endpoint-response states for the recurrent loop state R_126\n")
        f.write("Each hexadecimal integer stores the row-major 16-bit packed matrix.\n")
        f.write("=" * 78 + "\n\n")
        for pair in PAIR_INDICES:
            f.write(f"{pair}: 0x{int(Rmap[pair]):04x}\n")


def find_record_at_dimension(records, n):
    matches = [rec for rec in records if int(rec["n"]) == int(n)]
    if len(matches) != 1:
        raise ValueError(f"Expected exactly one endpoint-state record at n={n}, found {len(matches)}")
    return matches[0]


def write_report(entry_audit, loop_audit, replay_audit, R126, R134, R142, loop_ok, replay_ok):
    total_steps = len(entry_audit) + len(loop_audit)
    total_pair_tests = sum(item["pair_schur_tests"] for item in entry_audit + loop_audit)
    with open(REPORT_FILE, "w") as f:
        f.write("=" * 78 + "\n")
        f.write("Verifier for the n = 2 mod 4 recurrent-loop certificate\n")
        f.write("=" * 78 + "\n\n")
        f.write(f"input_endpoint_graph_file={EDGE_GRAPH_FILE}\n")
        f.write(f"start_dimension={START_DIMENSION}\n")
        f.write(f"entry_steps_checked={len(entry_audit)}\n")
        f.write(f"loop_steps_checked={len(loop_audit)}\n")
        f.write(f"finite_steps_checked_before_replay={total_steps}\n")
        f.write(f"pairwise_Schur_nonsingularity_tests_before_replay={total_pair_tests}\n\n")

        f.write("Entry certificate audit\n")
        f.write("-" * 78 + "\n")
        for item in entry_audit:
            f.write(
                f"{item['from_n']} -> {item['to_n']}: patterns={item['patterns']}; "
                f"pair_tests={item['pair_schur_tests']}\n"
            )
        f.write("\n")

        f.write("Loop certificate audit\n")
        f.write("-" * 78 + "\n")
        for item in loop_audit:
            f.write(
                f"{item['from_n']} -> {item['to_n']}: patterns={item['patterns']}; "
                f"pair_tests={item['pair_schur_tests']}\n"
            )
        f.write("\n")

        f.write("Exact loop identity\n")
        f.write("-" * 78 + "\n")
        f.write(f"R_134_equals_R_126={bool(loop_ok)}\n")
        if not loop_ok:
            f.write(f"differences={state_difference_list(R126, R134)}\n")
        f.write("\n")

        f.write("One additional loop replay sanity check\n")
        f.write("-" * 78 + "\n")
        f.write(f"R_142_equals_R_134={bool(replay_ok)}\n")
        if not replay_ok:
            f.write(f"differences={state_difference_list(R134, R142)}\n")
        f.write("\n")

        f.write("Verdict\n")
        f.write("-" * 78 + "\n")
        f.write(f"finite_recurrent_loop_certificate_verified={bool(loop_ok and replay_ok)}\n")
        f.write(f"packed_loop_state_written_to={LOOP_STATE_PACKED_FILE}\n")


def main():
    print()
    print("=" * 78)
    print("Verifying the finite n = 2 mod 4 recurrent-loop certificate")
    print("=" * 78)
    print(f"Endpoint-state input: {EDGE_GRAPH_FILE}")
    print()

    if not EDGE_GRAPH_FILE.exists():
        raise FileNotFoundError(
            f"Missing {EDGE_GRAPH_FILE}. Supply the saved endpoint-state graph record file "
            "from the finite chain computation."
        )

    initialize_inv4_table()
    records = parse_edge_state_graphs(EDGE_GRAPH_FILE)
    record_106 = find_record_at_dimension(records, START_DIMENSION)
    R106 = record_to_Rmap(record_106)

    R126, entry_audit = apply_certificate_sequence(R106, ENTRY_CERTIFICATES)
    R134, loop_audit = apply_certificate_sequence(R126, LOOP_CERTIFICATES)
    loop_ok = rmap_equal(R126, R134)

    # Since R134=R126, replaying the same loop must return to the same state.
    # We compute it once as a readable independent sanity check.
    R142, replay_audit = apply_certificate_sequence(R134, [
        (134, 138, LOOP_CERTIFICATES[0][2]),
        (138, 142, LOOP_CERTIFICATES[1][2]),
    ])
    replay_ok = rmap_equal(R134, R142)

    write_packed_state(R126, LOOP_STATE_PACKED_FILE)
    write_report(entry_audit, loop_audit, replay_audit, R126, R134, R142, loop_ok, replay_ok)

    print("Entry certificates checked: PASSED")
    print(f"Loop identity R_134 = R_126: {loop_ok}")
    print(f"One replay identity R_142 = R_134: {replay_ok}")
    print(f"Report written to: {REPORT_FILE}")
    print(f"Packed R_126 state written to: {LOOP_STATE_PACKED_FILE}")
    print()

    if not (loop_ok and replay_ok):
        raise RuntimeError("The recurrent-loop certificate verification failed.")


if __name__ == "__main__":
    main()
