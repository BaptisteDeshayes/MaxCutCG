from tqdm import tqdm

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