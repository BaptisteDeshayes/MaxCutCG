from platform import node

from tqdm import tqdm
from collections import defaultdict
import networkx as nx
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors



def greedy_edge_partition_with_overlap_limit(
    G,
    k,
    max_usage=10,
    fail_mode="raise",
    verbose=False
):
    """
    Partitionne les arêtes d’un graphe en sous-graphes de taille <= k
    avec une CONTRAINTE DURE sur le nombre d’utilisations des noeuds.
    + priorité aux voisins pour construire des sous-graphes cohérents
    """

    uncovered_edges = set(tuple(sorted(e)) for e in G.edges())

    partitions_nodes = []
    partitions_edges = []

    node_usage = defaultdict(int)

    # =========================
    # UTILS
    # =========================
    def edge_weight(u, v):
        return G[u][v].get("weight", 1)

    def fail(msg):
        return {
            "success": False,
            "partitions_nodes": None,
            "partitions_edges": None,
            "max_usage": None,
            "error": msg
        }

    def feasible(node):
        return node_usage[node] < max_usage

    def gain(node, partition):
        if not feasible(node):
            return float("-inf")

        score = 0

        for p in partition:
            if G.has_edge(node, p):
                edge = tuple(sorted((node, p)))
                w = edge_weight(node, p)

                if edge in uncovered_edges:
                    score += 2 * w
                

        if score == 0:
            return float("-inf")

        return score

    total_edges = len(uncovered_edges)
    pbar = tqdm(total=total_edges, desc="Partitioning", unit="edge")

    iteration = 0

    # =========================
    # MAIN LOOP
    # =========================
    while uncovered_edges:
        iteration += 1

        # =========================
        # CHECK IMPOSSIBLE GLOBAL
        # =========================
        for u, v in uncovered_edges:
            if not feasible(u) and not feasible(v):
                pbar.close()
                return fail(
                    f"Impossible: edge {(u, v)} cannot be covered "
                    f"(both nodes reached max_usage={max_usage})"
                )

        # =========================
        # SCORE DES NOEUDS (SEED)
        # =========================
        node_score = {}
        for u, v in uncovered_edges:
            w = edge_weight(u, v)

            if feasible(u):
                node_score[u] = node_score.get(u, 0) + w
            if feasible(v):
                node_score[v] = node_score.get(v, 0) + w

        if not node_score:
            pbar.close()
            return fail("Impossible: no feasible node left to start a partition")

        seed = max(node_score, key=node_score.get)
        partition = {seed}

        # =========================
        # EXPANSION AVEC VOISINAGE
        # =========================
        frontier = set(G.neighbors(seed))

        while len(partition) < k:

            # priorité aux voisins
            neighbor_candidates = [
                n for n in frontier
                if n not in partition and feasible(n)
            ]

            if neighbor_candidates:
                candidates = neighbor_candidates
            else:
                # fallback global
                candidates = [
                    n for n in G.nodes()
                    if n not in partition and feasible(n)
                ]

            if not candidates:
                break

            best_node = max(candidates, key=lambda n: gain(n, partition))
            best_gain = gain(best_node, partition)

            if best_gain <= 0:
                break

            partition.add(best_node)

            # 🔥 mise à jour dynamique du voisinage
            frontier.update(G.neighbors(best_node))

        # =========================
        # ARÊTES COUVERTES
        # =========================
        partition_edges = set()
        edges_to_remove = set()

        for u, v in uncovered_edges:
            if u in partition and v in partition:
                edge = (u, v)
                partition_edges.add(edge)
                edges_to_remove.add(edge)

        # =========================
        # FALLBACK
        # =========================
        if not edges_to_remove:
            possible_edges = [
                (u, v) for (u, v) in uncovered_edges
                if feasible(u) and feasible(v)
            ]

            if not possible_edges:
                pbar.close()
                return fail(
                    "Impossible: no feasible edge left under max_usage constraint"
                )

            u, v = max(possible_edges, key=lambda e: edge_weight(*e))

            partition = {u, v}
            partition_edges = {(u, v)}
            edges_to_remove = {(u, v)}

            if verbose:
                print(f"[Fallback] Forced edge: {(u, v)}")

        # =========================
        # UPDATE USAGE
        # =========================
        for n in partition:
            node_usage[n] += 1

            if node_usage[n] > max_usage:
                pbar.close()
                return fail(
                    f"Constraint violated: node {n} exceeded max_usage={max_usage}"
                )

        partitions_nodes.append(partition)
        partitions_edges.append(partition_edges)

        uncovered_edges -= edges_to_remove
        pbar.update(len(edges_to_remove))

        if verbose:
            pbar.set_postfix({
                "iter": iteration,
                "remaining": len(uncovered_edges),
                "last_size": len(partition)
            })


    partitions_nodes, partitions_edges = merge_partitions(partitions_nodes, partitions_edges, k)

    pbar.close()



    # =========================
    # CHECK FINAL
    # =========================
    all_edges = set()
    for part in partitions_edges:
        for e in part:
            if e in all_edges:
                return fail(f"Duplicate edge found: {e}")
            all_edges.add(e)

    if all_edges != set(tuple(sorted(e)) for e in G.edges()):
        return fail("Error: some edges are missing or duplicated")

    max_node_usage = max(node_usage.values()) if node_usage else 0

    return {
        "success": True,
        "subgraphs": partitions_nodes,
        "partitions_edges": partitions_edges,
        "max_usage": max_node_usage,
        "error": None
    }




# =========================
# FUSION DES PETITES PARTITIONS
# =========================
def merge_partitions(partitions_nodes, partitions_edges, k):
    merged = True
    while merged:
        merged = False
        n = len(partitions_nodes)
        for i in range(n):
            for j in range(i + 1, n):
                part_i = partitions_nodes[i]
                part_j = partitions_nodes[j]

                if len(part_i | part_j) <= k:
                    # priorité aux intersections
                    if part_i & part_j or len(part_i | part_j) <= k:
                        partitions_nodes[i] = part_i | part_j
                        partitions_edges[i] = partitions_edges[i] | partitions_edges[j]
                        # supprime la partition j
                        partitions_nodes.pop(j)
                        partitions_edges.pop(j)
                        merged = True
                        break
            if merged:
                break
    return partitions_nodes, partitions_edges




from pyvis.network import Network
import matplotlib.colors as mcolors
from collections import defaultdict


def visualize_partitions(G, partitions_nodes, partitions_edges, output_file="graph.html"):
    net = Network(height="800px", width="100%", notebook=False)

    # Active la physique (important pour drag & mouvement)
    net.barnes_hut()
    net.toggle_physics(True)

    # Palette couleurs
    colors = list(mcolors.TABLEAU_COLORS.values())
    n_colors = len(colors)

    # =========================
    # COULEUR DES ARÊTES
    # =========================
    edge_colors = {}
    for idx, edges in enumerate(partitions_edges):
        color = colors[idx % n_colors]
        for u, v in edges:
            edge_colors[tuple(sorted((u, v)))] = color

    # =========================
    # COULEUR DES NOEUDS
    # =========================
    node_count_color = {n: defaultdict(int) for n in G.nodes()}

    for idx, nodes in enumerate(partitions_nodes):
        color = colors[idx % n_colors]
        for n in nodes:
            node_count_color[n][color] += 1

    node_colors = {
        n: max(counter, key=counter.get)
        for n, counter in node_count_color.items()
    }

    # =========================
    # POSITION (KAMADA-KAWAI)
    # =========================
    pos = nx.kamada_kawai_layout(G)

    # =========================
    # AJOUT DES NOEUDS
    # =========================
    for node in G.nodes():
        net.add_node(
            node,
            label=str(node),
            color=node_colors[node],
            title=f"Node: {node}<br>Degree: {G.degree[node]}",
            x=pos[node][0] * 500,
            y=pos[node][1] * 500,
            physics=False   # ou False selon effet voulu
        )

    # =========================
    # AJOUT DES ARÊTES
    # =========================
    for u, v in G.edges():
        color = edge_colors.get(tuple(sorted((u, v))), "#333333")

        net.add_edge(
            u,
            v,
            color=color,
            title=f"{u} - {v}"
        )

    # =========================
    # OPTIONS (important pour UX)
    # =========================
    net.set_options("""
    var options = {
      "physics": {
        "enabled": false
      },
      "interaction": {
        "dragNodes": true,
        "dragView": true,
        "zoomView": true
      }
    }
    """)

    # =========================
    # EXPORT HTML
    # =========================
    net.write_html(output_file)