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

# ========= 4. Appel Metis =========
def run_metis(graph_path, k, imbalance=0.03):
    """
    Lance gpmetis et retourne la partition
    """
    # METIS utilise un "ufactor" au lieu de imbalance
    # ufactor = imbalance * 1000 (approx)
    ufactor = int(imbalance * 1000)

    cmd = [
        "gpmetis",
        graph_path,
        str(k),
        f"-ufactor={ufactor}"
    ]

    try:
        subprocess.run(cmd, check=True)
    except subprocess.CalledProcessError:
        raise RuntimeError("METIS a crashé.")

    output_path = f"{graph_path}.part.{k}"

    if not os.path.exists(output_path):
        raise RuntimeError("METIS n'a pas produit de fichier de sortie")

    return read_partition(output_path)

# ========= 5. Partition récursive =========
def partition_with_max_size(G, max_size, imbalance=0.1):
    n = G.number_of_nodes()
    if n <= max_size:
        return [list(G.nodes())]
    k = math.ceil(n / max_size)
    with tempfile.TemporaryDirectory() as tmp:
        graph_path = os.path.join(tmp, "graph.metis")
        nodes_order = write_metis(G, graph_path)
        parts = run_metis(graph_path, k, imbalance)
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
    return [(u, v) for u, v in G.edges() if node_to_blocks[u].isdisjoint(node_to_blocks[v])]

# ========= 8. Correction =========
def assign_cut_edges(G, subgraphs_nodes, max_size, report_every=50):
    # Initialisation
    node_to_blocks = {n: {i} for i, nodes in enumerate(subgraphs_nodes) for n in nodes}
    subgraphs_sets = [set(nodes) for nodes in subgraphs_nodes]
    cut_edges = find_cut_edges_updated(G, subgraphs_sets, node_to_blocks)

    step = 0
    i = 0
    while i < len(cut_edges):
        u, v = cut_edges[i]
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

        # Supprimer l’arête si ajout effectué
        if added:
            cut_edges.pop(i)
            i -= 1

        i += 1
        step += 1

        # Affichage périodique
        if step % report_every == 0 or not cut_edges:
            print(f"Étape {step}: {len(cut_edges)} arêtes coupées restantes")
            print(f"Taille des sous-graphes: {[len(s) for s in subgraphs_sets]}")

    # =========================
    # Fusion des sous-graphes si possible
    # =========================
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

# ========= MAIN =========
if __name__ == "__main__":
    path = "Instances_MAX-CUT/biqbin_instances/G13_graph.txt"
    max_size = 12
    G = read_biqmac_sparse(path)

    # Partition initiale
    subgraphs_nodes = partition_with_max_size(G, max_size)
    print("\n=== PARTITION INITIALE ===")
    print(f"Nombre de sous-graphes: {len(subgraphs_nodes)}")
    print("Tailles:", [len(sg) for sg in subgraphs_nodes])
    print_subgraphs(subgraphs_nodes)

    # Arêtes coupées avant correction
    node_to_blocks_init = {n: {i} for i, nodes in enumerate(subgraphs_nodes) for n in nodes}
    subgraphs_sets_init = [set(nodes) for nodes in subgraphs_nodes]
    cut_edges_before = find_cut_edges_updated(G, subgraphs_sets_init, node_to_blocks_init)
    print(f"\nNombre d'arêtes coupées avant correction: {len(cut_edges_before)}")

    # Correction
    subgraphs_nodes, subgraphs_sets, node_to_blocks = assign_cut_edges(G, subgraphs_nodes, max_size=15)

    # Arêtes coupées après correction
    cut_edges_after = find_cut_edges_updated(G, subgraphs_sets, node_to_blocks)
    print(f"\nNombre d'arêtes coupées après correction: {len(cut_edges_after)}")
    print(cut_edges_after)

    print("\n=== APRÈS CORRECTION ===")
    print("Tailles:", [len(sg) for sg in subgraphs_nodes])
    print_subgraphs(subgraphs_nodes)


    # Calcul des degrés
    degrees = [deg for _, deg in G.degree()]
    max_degree = max(degrees)
    avg_degree = sum(degrees) / len(degrees)

    print(f"\nDegré maximal des noeuds : {max_degree}")
    print(f"Degré moyen des noeuds : {avg_degree:.2f}")