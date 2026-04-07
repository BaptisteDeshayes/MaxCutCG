from tqdm import tqdm
from collections import defaultdict

from tqdm import tqdm
from collections import defaultdict

def greedy_edge_partition_improved(G, k, alpha=5.0, verbose=False):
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
        si alpha=0, pas de pénalisation (comportement classique).
        Plus alpha est grand, plus les partitions auront tendance à être disjointes.

    verbose : bool, optionnel (default=False)
        Si True, affiche des informations de progression.

    Output
    ------
    partitions_nodes : list of set
    partitions_edges : list of set
    '''

    # Normalisation stricte des arêtes
    uncovered_edges = set(tuple(sorted(e)) for e in G.edges())

    partitions_nodes = []
    partitions_edges = []

    node_usage = defaultdict(int)

    def edge_weight(u, v):
        return G[u][v].get("weight", 1)

    def gain(node, partition):
        score = 0
        for p in partition:
            if G.has_edge(node, p):
                edge = tuple(sorted((node, p)))
                w = edge_weight(node, p)

                if edge in uncovered_edges:
                    score += 2 * w
                else:
                    score += 0.5 * w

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

        # Score des noeuds
        node_score = {}
        for u, v in uncovered_edges:
            w = edge_weight(u, v)
            node_score[u] = node_score.get(u, 0) + w
            node_score[v] = node_score.get(v, 0) + w

        # Seed
        seed = max(node_score, key=lambda n: node_score[n] / (1 + node_usage[n]))
        partition = {seed}

        # Expansion gloutonne
        while len(partition) < k:
            candidates = [n for n in G.nodes() if n not in partition]
            if not candidates:
                break

            best_node = max(candidates, key=lambda n: gain(n, partition))
            best_gain = gain(best_node, partition)

            if best_gain <= 0:
                break

            partition.add(best_node)

        # Arêtes couvertes
        partition_edges = set()
        edges_to_remove = set()

        for u, v in uncovered_edges:
            if u in partition and v in partition:
                edge = (u, v)  # déjà normalisé
                partition_edges.add(edge)
                edges_to_remove.add(edge)

        # Fallback
        if not edges_to_remove:
            u, v = max(uncovered_edges, key=lambda e: edge_weight(*e))
            partition = {u, v}
            edge = (u, v)
            partition_edges = {edge}
            edges_to_remove = {edge}

            if verbose:
                print(f"[Fallback] Forced edge: {(u, v)}")

        # Update usage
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
    # PHASE 2 : FUSION CORRIGÉE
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
                    # 🔥 CORRECTION : on ne recrée PAS les arêtes
                    new_edges = partitions_edges[i] | partitions_edges[j]

                    partitions_nodes[i] = union_nodes
                    partitions_edges[i] = new_edges

                    partitions_nodes.pop(j)
                    partitions_edges.pop(j)

                    merged = True
                    break
            if merged:
                break

    # =========================
    # CHECK FINAL (sécurité)
    # =========================
    all_edges = set()
    for part in partitions_edges:
        for e in part:
            if e in all_edges:
                raise ValueError(f"Duplicate edge found: {e}")
            all_edges.add(e)

    assert all_edges == set(tuple(sorted(e)) for e in G.edges()), \
        "Erreur : certaines arêtes sont perdues ou dupliquées !"
    
    max_node_usage = max(node_usage.values()) if node_usage else 0

    return partitions_nodes, partitions_edges, max_node_usage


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





def greedy_edge_partition_with_overlap_limit(G,k,max_usage=10,fail_mode="raise", verbose=False):
    """
    Partitionne les arêtes d’un graphe en sous-graphes de taille <= k
    avec une CONTRAINTE DURE sur le nombre d’utilisations des noeuds.

    Paramètres
    ----------
    G : networkx.Graph

    k : int
        Taille max des partitions (nombre de noeuds)

    max_usage : int
        Nombre max de partitions auxquelles un noeud peut appartenir

    fail_mode : str
        - "raise"  : lève une erreur si impossible
        - "return" : retourne (None, message)

    verbose : bool

    Output
    ------
    Dict avec les clés :
    - "success" : bool
    - "partitions_nodes" : list of set (ou None si échec)
    - "partitions_edges" : list of set (ou None si échec)
    - "max_usage" : int (ou None si échec)
    - "error" : str (message d'erreur ou None si succès)
    """

    uncovered_edges = set(tuple(sorted(e)) for e in G.edges())

    partitions_nodes = []
    partitions_edges = []

    node_usage = defaultdict(int)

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
                else:
                    score += 0.5 * w

        return score

    total_edges = len(uncovered_edges)
    pbar = tqdm(total=total_edges, desc="Partitioning", unit="edge")

    iteration = 0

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
        # SCORE DES NOEUDS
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

        # =========================
        # SEED
        # =========================
        seed = max(node_score, key=node_score.get)
        partition = {seed}

        # =========================
        # EXPANSION GLOUTONNE
        # =========================
        while len(partition) < k:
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
        # FALLBACK (sécurisé)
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
                "last_part_size": len(partition)
            })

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
        "partitions_nodes": partitions_nodes,
        "partitions_edges": partitions_edges,
        "max_usage": max_node_usage,
        "error": None
    }