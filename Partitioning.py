from tqdm import tqdm
from collections import defaultdict

def greedy_edge_partition_improved(G, k, alpha=1.0, verbose=False):
    '''
    Partitionne les arêtes d’un graphe en sous-graphes denses de taille bornée
    en utilisant une approche gloutonne améliorée avec pénalisation du recouvrement.

    Paramètres
    ----------
    G : networkx.Graph
        Graphe d’entrée. Les arêtes peuvent avoir un attribut "weight".
        Si absent, un poids de 1 est utilisé par défaut.

    k : int
        Nombre maximum de nœuds autorisés par sous-graphe.

    alpha : float, optionnel (default=1.0)
        Coefficient de pénalisation pour la réutilisation des nœuds.
        Plus alpha est élevé, moins les nœuds sont partagés entre sous-graphes.

    verbose : bool, optionnel (default=False)
        Si True, affiche des informations de progression et debug.

    Output
    ------
    partitions_nodes : list of set
        Liste des sous-graphes sous forme d’ensembles de nœuds.

    partitions_edges : list of set
        Liste des sous-graphes sous forme d’ensembles d’arêtes (tuples (u, v)).
    '''
    
    uncovered_edges = set(tuple(sorted(e)) for e in G.edges())
    partitions_nodes = []
    partitions_edges = []

    node_usage = defaultdict(int)

    def edge_weight(u, v):
        return G[u][v].get("weight", 1)

    # ---- Gain global ----
    def gain(node, partition):
        score = 0
        for p in partition:
            if G.has_edge(node, p):
                edge = tuple(sorted((node, p)))
                w = edge_weight(node, p)

                if edge in uncovered_edges:
                    score += 2 * w      # bonus
                else:
                    score += 0.5 * w    # pénalité

        penalty = alpha * node_usage[node]
        return score - penalty

    total_edges = len(uncovered_edges)
    pbar = tqdm(total=total_edges, desc="Partitioning", unit="edge")

    iteration = 0

    # =========================
    # PHASE 1 : CONSTRUCTION
    # =========================
    while uncovered_edges:
        iteration += 1

        # ---- Score des noeuds ----
        node_score = {}
        for u, v in uncovered_edges:
            w = edge_weight(u, v)
            node_score[u] = node_score.get(u, 0) + w
            node_score[v] = node_score.get(v, 0) + w

        # ---- Seed amélioré ----
        seed = max(node_score, key=lambda n: node_score[n] / (1 + node_usage[n]))
        partition = {seed}

        # ---- Expansion gloutonne globale ----
        while len(partition) < k:
            candidates = [n for n in G.nodes() if n not in partition]
            if not candidates:
                break

            best_node = max(candidates, key=lambda n: gain(n, partition))
            best_gain = gain(best_node, partition)

            if best_gain <= 0:
                break

            partition.add(best_node)

        # ---- Arêtes couvertes ----
        partition_edges = set()
        edges_to_remove = set()

        for u, v in uncovered_edges:
            if u in partition and v in partition:
                edge = tuple(sorted((u, v)))
                partition_edges.add(edge)
                edges_to_remove.add(edge)

        # ---- Fallback ----
        if not edges_to_remove:
            u, v = max(uncovered_edges, key=lambda e: edge_weight(*e))

            partition = {u, v}
            edge = tuple(sorted((u, v)))
            partition_edges = {edge}
            edges_to_remove = {edge}

            if verbose:
                print(f"[Fallback] Forced edge: {(u, v)}")

        # ---- Update usage ----
        for n in partition:
            node_usage[n] += 1

        partitions_nodes.append(partition)
        partitions_edges.append(partition_edges)

        uncovered_edges -= edges_to_remove
        pbar.update(len(edges_to_remove))

        if verbose:
            pbar.set_postfix({
                "iter": iteration,
                "remaining": len(uncovered_edges),
                "last_part_size": len(partition)
            })

    pbar.close()

    # =========================
    # PHASE 2 : FUSION
    # =========================
    if verbose:
        print("\n[Post-processing] Merging partitions...")

    merged = True
    while merged:
        merged = False
        n = len(partitions_nodes)

        for i in range(n):
            for j in range(i + 1, n):
                nodes_i = partitions_nodes[i]
                nodes_j = partitions_nodes[j]

                union_nodes = nodes_i | nodes_j

                if len(union_nodes) <= k:
                    # Fusion possible
                    new_edges = set()

                    for u in union_nodes:
                        for v in union_nodes:
                            if u < v and G.has_edge(u, v):
                                new_edges.add((u, v))

                    # Gain = plus d'arêtes ?
                    if len(new_edges) >= len(partitions_edges[i]) + len(partitions_edges[j]):
                        partitions_nodes[i] = union_nodes
                        partitions_edges[i] = new_edges

                        partitions_nodes.pop(j)
                        partitions_edges.pop(j)

                        merged = True
                        break
            if merged:
                break

    return partitions_nodes, partitions_edges


def greedy_edge_partition(G, k, verbose=False):
    uncovered_edges = set(G.edges())
    partitions_nodes = []
    partitions_edges = []

    def edge_weight(u, v):
        return G[u][v].get("weight", 1)

    total_edges = len(uncovered_edges)

    # Barre de progression
    pbar = tqdm(total=total_edges, desc="Partitioning", unit="edge")

    iteration = 0

    while uncovered_edges:
        iteration += 1

        # ---- Score des noeuds ----
        node_score = {}
        for u, v in uncovered_edges:
            w = edge_weight(u, v)
            node_score[u] = node_score.get(u, 0) + w
            node_score[v] = node_score.get(v, 0) + w

        # ---- Seed ----
        seed = max(node_score, key=node_score.get)
        partition = {seed}

        # ---- Voisins triés ----
        neighbors = sorted(
            G.neighbors(seed),
            key=lambda n: edge_weight(seed, n),
            reverse=True
        )

        for n in neighbors:
            if len(partition) >= k:
                break
            partition.add(n)

        # ---- Arêtes couvertes ----
        partition_edges = set()
        edges_to_remove = set()


        for u, v in uncovered_edges:
            if u in partition and v in partition:
                edge = tuple(sorted((u, v)))
                partition_edges.add(edge)
                edges_to_remove.add((u, v))

        # ---- Sécurité anti boucle infinie ----
        if not edges_to_remove:
            u, v = max(uncovered_edges, key=lambda e: edge_weight(*e))

            partition = {u, v}
            partition_edges = {tuple(sorted((u, v)))}
            edges_to_remove = {(u, v)}

            if verbose:
                print(f"[Fallback] Forced edge: {(u, v)}")

        # ---- Update ----
        partitions_nodes.append(partition)
        partitions_edges.append(partition_edges)

    
        uncovered_edges -= edges_to_remove

        # Mise à jour de la barre
        pbar.update(len(edges_to_remove))

        if verbose:
            pbar.set_postfix({
                "iter": iteration,
                "remaining": len(uncovered_edges),
                "last_part_size": len(partition)
            })

    pbar.close()

    return partitions_nodes, partitions_edges