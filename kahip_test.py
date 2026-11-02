import os
import math
import subprocess
import tempfile
import networkx as nx
import matplotlib.pyplot as plt


# ========= 1. Lecture BIQMAC =========
def read_biqmac_sparse(path):
    G = nx.Graph()
    with open(path, "r") as f:
        n, m = map(int, f.readline().split())
        G.add_nodes_from(range(n))

        for line in f:
            if not line.strip():
                continue
            i, j, w = line.split()
            i, j = int(i) - 1, int(j) - 1
            w = float(w)
            if G.has_edge(i, j):
                G[i][j]["weight"] += w
            else:
                G.add_edge(i, j, weight=w)
    return G


# ========= 2. Export METIS =========
def write_metis(G, path):
    nodes = sorted(G.nodes())
    node_to_idx = {n: i for i, n in enumerate(nodes)}
    n = len(nodes)
    m = G.number_of_edges()
    with open(path, "w") as f:
        f.write(f"{n} {m} 1\n")
        for n in nodes:
            line = []
            for j in G.neighbors(n):
                w = G[n][j].get("weight", 1)
                w = max(1, int(round(w)))
                line.append(f"{node_to_idx[j]+1} {w}")
            f.write(" ".join(line) + "\n")
    return nodes


# ========= 3. Lire partition =========
def read_partition(path):
    parts = []
    with open(path) as f:
        for line in f:
            parts.append(int(line.strip()))
    return parts


# ========= 4. Appel KaHIP =========
def run_kahip(graph_path, k, imbalance=0.03):
    # EN loacal
    kaffpa_path = "/home/lipn/env/qantumenv/lib/python3.12/site-packages/bin/kaffpa"
    # Sur Magi
    #kaffpa_path = "/home/dist/deshayes/KaHIP/build/kaffpa"

    output_path = graph_path + ".part"
    cmd = [
        kaffpa_path,
        graph_path,
        f"--k={k}",
        f"--imbalance={imbalance}",
        "--preconfiguration=strong",
        f"--output_filename={output_path}",
    ]
    try:
        subprocess.run(cmd, check=True)
    except subprocess.CalledProcessError:
        raise RuntimeError("KaHIP a crashé.")
    if not os.path.exists(output_path):
        raise RuntimeError("KaHIP n'a pas produit de fichier de sortie")
    return read_partition(output_path)


# ========= 5. Partition récursive =========
def partition_with_max_size(G, max_size, imbalance=0.1):
    n = G.number_of_nodes()
    if n <= max_size:
        return [list(G.nodes())]
    k = math.ceil((n / max_size) + 0.05 * n)
    with tempfile.TemporaryDirectory() as tmp:
        graph_path = os.path.join(tmp, "graph.metis")
        nodes_order = write_metis(G, graph_path)
        parts = run_kahip(graph_path, k, imbalance)
    blocks = {}
    for node, p in zip(nodes_order, parts):
        blocks.setdefault(p, []).append(node)
    result = []
    for nodes in blocks.values():
        if len(nodes) > max_size:
            subG = G.subgraph(nodes).copy()
            result.extend(partition_with_max_size(subG, max_size, imbalance))
        else:
            result.append(nodes)
    return result


# ========= 6. Affichage =========
def print_subgraphs(subgraphs_nodes):
    for i, nodes in enumerate(subgraphs_nodes):
        print(f"\nSous-graphe {i}: Taille={len(nodes)}, Noeuds={sorted(nodes)}")


# ========= 7. Arêtes coupées =========
def find_cut_edges_updated(G, subgraphs_sets, node_to_blocks):
    # Uniquement les arêtes où u et v n'ont aucun sous-graphe en commun
    return [
        (u, v) for u, v in G.edges() if node_to_blocks[u].isdisjoint(node_to_blocks[v])
    ]


# ========= 8. Correction =========
def assign_cut_edges(
    G, subgraphs_nodes, max_size, report_every=100, fusion=True, verbose=False
):
    # Initialisation
    node_to_blocks = {n: {i} for i, nodes in enumerate(subgraphs_nodes) for n in nodes}
    subgraphs_sets = [set(nodes) for nodes in subgraphs_nodes]
    cut_edges = find_cut_edges_updated(G, subgraphs_sets, node_to_blocks)

    step = 0
    while len(cut_edges) > 0:
        u, v = cut_edges[0]
        added = False

        # Tenter d'ajouter v à un sous-graphe de u
        for b in node_to_blocks[u]:
            if len(subgraphs_sets[b]) < max_size and v not in subgraphs_sets[b]:
                subgraphs_sets[b].add(v)
                node_to_blocks[v].add(b)
                added = True
                break

        # Si aucun ajout, tenter d'ajouter u à un sous-graphe de v
        if not added:
            for b in node_to_blocks[v]:
                if len(subgraphs_sets[b]) < max_size and u not in subgraphs_sets[b]:
                    subgraphs_sets[b].add(u)
                    node_to_blocks[u].add(b)
                    added = True
                    break

        # Si toujours aucun ajout, créer un nouveau sous-graphe avec {u, v}
        if not added:
            new_block_idx = len(subgraphs_sets)
            subgraphs_sets.append({u, v})
            node_to_blocks[u].add(new_block_idx)
            node_to_blocks[v].add(new_block_idx)
            added = True

        step += 1

        cut_edges = find_cut_edges_updated(G, subgraphs_sets, node_to_blocks)

        # Affichage périodique
        if (step % report_every == 0 or not cut_edges) and verbose:
            print(f"Étape {step}: {len(cut_edges)} arêtes coupées restantes")
            print(f"Taille des sous-graphes: {[len(s) for s in subgraphs_sets]}")

    # =========================
    # Fusion des sous-graphes si possible
    # =========================
    if fusion:
        merged = True
        while merged:
            merged = False
            n = len(subgraphs_sets)
            i = 0
            while i < n:
                j = i + 1
                while j < n:
                    if len(subgraphs_sets[i] | subgraphs_sets[j]) <= max_size:
                        # Fusionner j dans i
                        subgraphs_sets[i].update(subgraphs_sets[j])
                        for node in subgraphs_sets[j]:
                            node_to_blocks[node].add(i)
                            node_to_blocks[node].discard(j)
                        subgraphs_sets.pop(j)
                        merged = True
                        n -= 1
                        # On ne fait pas j += 1 car la liste a été modifiée
                    else:
                        j += 1
                i += 1

    return [list(s) for s in subgraphs_sets], subgraphs_sets, node_to_blocks


def compute_max_node_usage(node_to_blocks):
    return max(len(blocks) for blocks in node_to_blocks.values())


def compute_edge_partition(G, subgraphs_nodes):
    edge_partition = [set() for _ in subgraphs_nodes]
    assigned_edges = set()

    for i, nodes in enumerate(subgraphs_nodes):
        nodes_set = set(nodes)

        for u, v in G.edges():
            e = tuple(sorted((u, v)))

            if e in assigned_edges:
                continue

            if u in nodes_set and v in nodes_set:
                edge_partition[i].add(e)
                assigned_edges.add(e)

    return edge_partition


def full_partition(
    G,
    k=None,
    max_size=10,
    imbalance=0.1,
    fusion=True,
    correction_max_size=None,
    verbose=True,
):
    """
    Pipeline complet de partitionnement :
    1. Partition récursive avec KaHIP
    2. Correction des arêtes coupées
    3. Retourne partitions + arêtes coupées

    Paramètres
    ----------
    G : networkx.Graph
    k : int ou None
        Nombre de partitions initiales (optionnel, sinon calculé via max_size)
    max_size : int
        Taille max pour partition récursive
    imbalance : float
        Déséquilibre autorisé pour KaHIP
    fusion : bool
        Activer la phase de fusion dans la corrction
    correction_max_size : int ou None
        Taille max pour la phase de correction (si None → max_size)
    verbose : bool
        Affichage debug

    Retour
    ------
    dict avec :
        - "subgraphs" : liste des sous-graphes (listes de noeuds)
        - "cut_edges_before"
        - "cut_edges_after"
    """

    if correction_max_size is None:
        correction_max_size = max_size

    # ========= 1. Partition initiale =========
    if k is not None:
        # Partition directe avec k
        import tempfile, os

        with tempfile.TemporaryDirectory() as tmp:
            graph_path = os.path.join(tmp, "graph.metis")
            nodes_order = write_metis(G, graph_path)
            parts = run_kahip(graph_path, k, imbalance)

        blocks = {}
        for node, p in zip(nodes_order, parts):
            blocks.setdefault(p, []).append(node)

        subgraphs_nodes = list(blocks.values())

    else:
        # Partition récursive
        subgraphs_nodes = partition_with_max_size(G, max_size, imbalance)

    if verbose:
        print("\n=== PARTITION INITIALE ===")
        print(f"Nb sous-graphes: {len(subgraphs_nodes)}")
        print("Tailles:", [len(sg) for sg in subgraphs_nodes])

    # ========= 2. Arêtes coupées AVANT =========
    node_to_blocks_init = {
        n: {i} for i, nodes in enumerate(subgraphs_nodes) for n in nodes
    }
    subgraphs_sets_init = [set(nodes) for nodes in subgraphs_nodes]

    cut_edges_before = find_cut_edges_updated(
        G, subgraphs_sets_init, node_to_blocks_init
    )

    if verbose:
        print(f"Arêtes coupées avant: {len(cut_edges_before)}")

    print(f"Nombre de sous-graphes avant correction: {len(subgraphs_nodes)}")

    # ========= 3. Correction =========
    subgraphs_nodes, subgraphs_sets, node_to_blocks = assign_cut_edges(
        G, subgraphs_nodes, max_size=correction_max_size, fusion=fusion
    )

    # ========= 4. Arêtes coupées APRÈS =========
    cut_edges_after = find_cut_edges_updated(G, subgraphs_sets, node_to_blocks)

    if verbose:
        print(f"Arêtes coupées après: {len(cut_edges_after)}")

    print(f"Nombre de sous-graphes après correction: {len(subgraphs_nodes)}")

    # ========= 5. Edge partition =========
    edge_partition = compute_edge_partition(G, subgraphs_nodes)

    # ========= 6. Max node usage =========
    max_node_usage = compute_max_node_usage(node_to_blocks)

    return {
        "subgraphs": subgraphs_nodes,
        "partitions_edges": edge_partition,
        "max_usage": max_node_usage,
        "cut_edges_before": cut_edges_before,
        "cut_edges_after": cut_edges_after,
    }
