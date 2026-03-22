import numpy as np
from qiskit.circuit import Qubit

def compute_logical_importance(qc, n_logical):
    counts = np.zeros(n_logical)

    for inst, qargs, cargs in qc:
        name = inst.name.lower()

        if name in ("cx", "cz", "cp", "iswap"):
            if len(qargs) == 2:
                # QUBIT -> integer index in circuit
                l0 = qc.find_bit(qargs[0]).index
                l1 = qc.find_bit(qargs[1]).index

                counts[l0] += 1
                counts[l1] += 1

    return counts



def compute_first_second_neighbors(coupling_map, nphys):
    adj1 = {i: set() for i in range(nphys)}
    adj2 = {i: set() for i in range(nphys)}

    for (u, v) in coupling_map:
        adj1[u].add(v)
        adj1[v].add(u)

    for p in range(nphys):
        for n1 in adj1[p]:
            for n2 in adj1[n1]:
                if n2 != p:
                    adj2[p].add(n2)

    return adj1, adj2


def compute_physical_strength(coupling_map, nphys):
    adj1, adj2 = compute_first_second_neighbors(coupling_map, nphys)
    strengths = np.array([len(adj1[p]) + len(adj2[p]) for p in range(nphys)])
    return strengths, adj1, adj2


def floyd_warshall_distance(nphys, adj1):
    INF = 10**9
    dist = np.full((nphys, nphys), INF, dtype=float)

    for i in range(nphys):
        dist[i][i] = 0

    for u in adj1:
        for v in adj1[u]:
            dist[u][v] = 1
            dist[v][u] = 1

    for k in range(nphys):
        dk = dist[k]
        for i in range(nphys):
            dik = dist[i][k]
            if dik == INF:
                continue
            di = dist[i]
            for j in range(nphys):
                nd = dik + dk[j]
                if nd < di[j]:
                    di[j] = nd

    return dist


def print_physical_strengths(backend):
    config = backend.configuration()
    cm = getattr(config, "coupling_map", None)

    if cm is None:
        print("[QPU] No coupling map available.")
        return

    cm_unique = sorted({tuple(sorted(pair)) for pair in cm})

    N = config.num_qubits
    adjacency = {i: [] for i in range(N)}

    for u, v in cm_unique:
        adjacency[u].append(v)
        adjacency[v].append(u)

    print("\n========================================")
    print("[QPU] Physical Connectivity & Strengths")
    print("========================================")

    for q in range(N):
        deg = len(adjacency[q])
        neigh = adjacency[q]
        print(f"Qubit {q:2d} | degree {deg} | neighbors {neigh}")

    ranking = sorted(range(N), key=lambda q: len(adjacency[q]), reverse=True)
    print("\n[QPU] Ranking (highest degree first):")
    print(" → " + " , ".join(f"{q}(deg={len(adjacency[q])})" for q in ranking))

    print("========================================\n")


def apply_qaim(qc, G, backend, debug=False):
    config = backend.configuration()
    coupling_map = getattr(config, "coupling_map", None)

    if coupling_map is None or len(coupling_map) == 0:
        if debug:
            print("[QAIM] No coupling map skipping.")
        return qc, None

    n_logical = len(G.nodes())
    nphys = config.num_qubits

    program_counts = compute_logical_importance(qc, n_logical)
    logical_order = list(np.argsort(-program_counts))

    if debug:
        print("[QAIM] Logical importance (#CPHASE per qubit):", program_counts)
        print("[QAIM] Logical placement order:", logical_order)

    phys_strength, adj1, adj2 = compute_physical_strength(coupling_map, nphys)

    dist = floyd_warshall_distance(nphys, adj1)

    physical_order = list(np.argsort(-phys_strength))

    if debug:
        print("[QAIM] Physical strength:", phys_strength)
        print("[QAIM] Physical ranking:", physical_order)

    mapping = {}
    used_physical = set()

    first_logical = logical_order[0]
    best_phys = physical_order[0]

    mapping[first_logical] = best_phys
    used_physical.add(best_phys)

    if debug:
        print(f"[QAIM] Place L{first_logical} → P{best_phys} (highest phys strength)")

    for L in logical_order[1:]:
        neighbors = [v for (u, v) in G.edges() if u == L] + \
                    [u for (u, v) in G.edges() if v == L]

        placed_neighbors = [n for n in neighbors if n in mapping]

        if debug:
            print(f"\n[QAIM] Placing L{L} (neighbors={neighbors}, placed={placed_neighbors})")

        if len(placed_neighbors) == 0:
            for p in physical_order:
                if p not in used_physical:
                    mapping[L] = p
                    used_physical.add(p)
                    if debug:
                        print(f"[QAIM] → No neighbors placed, assign L{L} → P{p}")
                    break
            continue

        candidate_phys = set()
        for pn in placed_neighbors:
            phys_mapped = mapping[pn]
            candidate_phys |= adj1[phys_mapped] | adj2[phys_mapped]

        candidate_phys -= used_physical

        if len(candidate_phys) == 0:
            for p in physical_order:
                if p not in used_physical:
                    candidate_phys = {p}
                    if debug:
                        print("[QAIM] No physical neighbors available → fallback.")
                    break

        best_score = -1
        best_p = None

        for p in candidate_phys:
            strength = phys_strength[p]
            cumulative_distance = sum(dist[p][mapping[pn]] for pn in placed_neighbors)

            if cumulative_distance == 0:
                score = strength * 1e6
            else:
                score = strength / cumulative_distance

            if score > best_score:
                best_score = score
                best_p = p

        mapping[L] = best_p
        used_physical.add(best_p)

        if debug:
            print(f"[QAIM] → Assign L{L} → P{best_p} (score={best_score:.3f})")

    layout = {}
    for L, P in mapping.items():
        layout[qc.qubits[L]] = int(P)

    if debug:
        print("\n[QAIM] FINAL MAPPING:", layout)

    return qc, layout
