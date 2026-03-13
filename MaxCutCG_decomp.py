import numpy as np
from itertools import combinations
import networkx as nx
from scipy.optimize import linprog
import matplotlib
import matplotlib.pyplot as plt
import colorsys
import gurobipy as gp
from gurobipy import GRB

DEBUG = False

def generate_palette(n):
    palette = []
    for i in range(n):
        h = i / n
        s = 0.7
        v = 0.9
        r, g, b = colorsys.hsv_to_rgb(h, s, v)
        palette.append((int(r*255), int(g*255), int(b*255)))
    return palette


def draw_graph_solution(G, solution):
    """Draw the graph with the given solution (partition) and save or show it.

    Parameters
    ----------
    G : networkx.Graph
        Graph to draw.
    solution : dict
        Mapping node -> {0,1} indicating the cut assignment.
    """
    partition = [set(), set()]
    for node, side in solution.items():
        partition[side].add(node)

    
    draw_graph(G, partition, "solution.png")



def draw_graph(G, partition=None, filename=None):
    """Draw the graph (optionally colored by partition) and save or show it.

    Parameters
    ----------
    G : networkx.Graph
        Graph to draw.
    partition : dict, optional
        Mapping node -> {0,1} indicating the cut assignment.
    """


    pos = nx.spring_layout(G, seed=42)
    print(partition)
    if partition is None:
        node_colors = "lightblue"
    else:
        nb_node = len(G.nodes())
        node_colors = [None] * nb_node  # Initialize RGB lists
        palette = generate_palette(len(partition))
        for i, p in enumerate(partition):
            for v in p: 
                node_colors[v] = palette[i]  # Assign color to node v
                if DEBUG:
                    print(f"Node {v} in partition {i} with color {palette[i]}")
                



        # node_colors = []
        # for i, p in enumerate(partition):
            
        #     node_colors.extend([palette[i]] * len(p))

        node_colors = [(r/255, g/255, b/255) for (r,g,b) in node_colors]  

    nx.draw(G, pos, with_labels=True, node_color=node_colors, edge_color="gray", node_size=600)
    edge_labels = nx.get_edge_attributes(G, "weight")
    if edge_labels:
        nx.draw_networkx_edge_labels(G, pos, edge_labels=edge_labels)

    # If running in a headless environment (Agg backend), save the figure to a file.
    backend = matplotlib.get_backend().lower()
    if "agg" in backend:
        out_path = filename or "graph.png"
        plt.savefig(out_path, dpi=150, bbox_inches="tight")
        plt.close()
        print(f"Graph saved to {out_path} (backend={backend}). Open it with an image viewer to see it.")
    else:
        plt.show()
        plt.close()


def create_test_graph(n_vertices=7):
    """Create a test graph with n_vertices"""
    G = nx.Graph()
    G.add_nodes_from(range(n_vertices))
    
    # Add random edges with weights
    edges = [
        (0, 1, 2), (0, 2, 3), (1, 2, 1),
        (1, 3, 4), (2, 3, 2), (2, 4, 1),
        (3, 4, 3), (3, 5, 2), (4, 5, 1),
        (5, 6, 2), (4, 6, 3)
    ]
    
    for u, v, w in edges:
        if u < n_vertices and v < n_vertices:
            G.add_edge(u, v, weight=w)
    
    return G



def solve_max_cut_lp(G):
    """Solve the Max-Cut problem using linear programming relaxation."""
    m = gp.Model("max_cut_lp")
    m.setParam('OutputFlag', 0)  # Suppress Gurobi output

    # Create binary variables for each vertex
    x = m.addVars(G.nodes(), vtype=GRB.BINARY, name="x")

    # Objective: maximize the cut weight
    m.setObjective(
        gp.quicksum(
            G[u][v]['weight'] * (x[u] + x[v] - 2 * x[u] * x[v])
            for u, v in G.edges()
        ),
        GRB.MAXIMIZE
    )

    m.optimize()

    if m.status == GRB.OPTIMAL:
        return {v: int(x[v].X) for v in G.nodes()}, m.objVal
    else:
        raise ValueError("No optimal solution found.")


def solve_decomposition(G, partition):

    # ---------- Precompute cuts ----------
    cuts = {}
    for r, G_r in enumerate(partition):
        cuts[r] = []
        for k in find_subgraphs_cut(G_r):
            for part in k:
                cuts[r].append(frozenset(part))

    # ---------- Precompute weights ----------
    w = {}

    for r in cuts:
        w[r] = {}
        for s in cuts:
            if r > s:
                continue

            w[r][s] = {}

            for k, part_k in enumerate(cuts[r]):
                w[r][s][k] = {}

                for k_prime, part_k_prime in enumerate(cuts[s]):
                    w[r][s][k][k_prime] = compute_weights(part_k, part_k_prime, G)

    # ---------- Model ----------
    m = gp.Model("decomposition")
    m.setParam('OutputFlag', 1)

    # ---------- Variables ----------
    x = {}
    y = {}

    for r in cuts:
        x[r] = {}
        y[r] = {}

        for k in range(len(cuts[r])):

            y[r][k] = m.addVar(vtype=GRB.BINARY, name=f"y_{r}_{k}")

            x[r][k] = {
                0: m.addVar(vtype=GRB.BINARY, name=f"x_{r}_{k}_0"),
                1: m.addVar(vtype=GRB.BINARY, name=f"x_{r}_{k}_1")
            }

    # ---------- Objective ----------
    obj = gp.quicksum(
        w[r][s][k][k_prime] *
        (
            y[r][k] * y[s][k_prime]
            - gp.quicksum(x[r][k][i] * x[s][k_prime][i] for i in range(2))
        )
        for r in w
        for s in w[r]
        for k in w[r][s]
        for k_prime in w[r][s][k]
    )

    m.setObjective(obj, GRB.MAXIMIZE)

    # ---------- Constraints ----------
    for r in cuts:
        for k in range(len(cuts[r])):
            m.addConstr(
                gp.quicksum(x[r][k][i] for i in range(2)) == y[r][k],
                name=f"consistency_{r}_{k}"
            )

    for r in cuts:
        for k in range(0, len(cuts[r]), 2):
            m.addConstr(
                y[r][k] == y[r][k+1],
                name=f"complementarity_cut_{r}_{k}"
            )

    for r in cuts:
        m.addConstr(
            gp.quicksum(y[r][k] for k in range(0, len(cuts[r]), 2)) == 1,
            name=f"one_cut_per_subgraph_{r}"
        )

    # ---------- Solve ----------
    m.optimize()


    # ---------- Read solution ----------
    print("Optimal objective:", m.ObjVal)

    sol = read_decomposition_solution(m, partition)

    print("\nChosen sets:")
    for s in sol:
        print(s)

    draw_graph_solution(
        G,
        {v: sol[i]["side"] for i in range(len(sol)) for v in sol[i]["set"]}
    )
    #affichage des poids entre les différentes coupes choisies 
    print("\nWeights between chosen cuts:") 
    for i in range(len(sol)): 
        for j in range(i+1, len(sol)): 
            if sol[i]["side"] == sol[j]["side"]: 
                continue # Skip pairs on the same side of the cut
            r_i, k_i, side_i = sol[i]["subgraph"], sol[i]["k"], sol[i]["side"] 
            r_j, k_j, side_j = sol[j]["subgraph"], sol[j]["k"], sol[j]["side"] 
            
            if r_i <= r_j: 
                weight = w[r_i][r_j][k_i][k_j] 
            else: 
                weight = w[r_j][r_i][k_j][k_i] 
            print(f"Weight between subgraph {r_i} cut {k_i} side {side_i} and subgraph {r_j} cut {k_j} side {side_j}: {weight}")

    return sol




def read_decomposition_solution(model, partition):
    """Read xrki = 1 variables from the solved model and return the corresponding sets."""

    solution = []

    for var in model.getVars():
        if not var.VarName.startswith("x_"):
            if var.VarName.startswith("y_"):
                if round(var.X) > 0.5:
                    print(f"Variable {var.VarName} = {var.X}")

            continue

        if round(var.X) > 0.5:
            print(f"Variable {var.VarName} = {var.X}")
            _, r, k, i = var.VarName.split("_")
            r = int(r)
            k = int(k)
            i = int(i)

            # retrouver les ensembles correspondant à k
            cuts = list(find_subgraphs_cut(partition[r]))

            cut_id = k // 2
            side = k % 2

            subset = list(cuts[cut_id])[side]

            solution.append({
                "subgraph": r,
                "k": k,
                "side": i,
                "set": subset
            })

    return solution

def set_partitions(vertices, k=None):
    """Generate all partitions of a set of vertices.

    Parameters
    ----------
    vertices : iterable
        The vertices to partition.
    k : int or None
        If an integer is provided, generates only partitions with exactly `k` blocks.
        If None, generates all partitions (all possible numbers of blocks from 1 to len(vertices)).

    Returns
    -------
    list[list[set]]
        A list of partitions. Each partition is a list of sets (blocks).

    Notes
    -----
    The blocks are treated as unlabeled, so partitions that differ only by block ordering
    are not duplicated.
    """

    verts = list(vertices)
    n = len(verts)
    if k is not None and (k < 1 or k > n):
        return []

    partitions = []

    def helper(i, current):
        if i == n:
            if k is None or len(current) == k:
                # Make deep copies of the blocks to avoid mutation issues
                partitions.append([set(block) for block in current])
            return

        x = verts[i]
        # Try adding x to each existing block
        for block in current:
            block.add(x)
            helper(i + 1, current)
            block.remove(x)

        # Try creating a new block with x (only if it doesn't exceed k)
        if k is None or len(current) < k:
            current.append({x})
            helper(i + 1, current)
            current.pop()

    helper(0, [])
    return partitions


def find_subgraphs_cut(vertices):
    """Return all 2-way partitions (cuts) of the given set of vertices.

    Each partition is returned as a tuple (A, B), where A and B are disjoint sets and
    A union B = vertices.
    """

    parts = set_partitions(vertices, k=2)
    # Convert list-of-sets representation to tuple for backward compatibility.
    return [(p[0], p[1]) for p in parts]


def compute_weights(a, b, G):
    """Compute the weight between two sets of vertices."""
    weight = 0
    for u in a:
        for v in b:
            if G.has_edge(u, v):
                weight += G[u][v]['weight']
    return weight



if __name__ == "__main__":
    G = create_test_graph()
    print("Test graph created with vertices:", list(G.nodes()))
    print("Edges with weights:")
    for u, v, data in G.edges(data=True):
        print(f"  ({u}, {v}): {data['weight']}")

    partition = [{1, 2, 3, 0}, {4, 5, 6}]

    draw_graph(G, partition)

    solution, obj_val = solve_max_cut_lp(G)
    print("Optimal partition:", solution)
    print("Optimal cut value:", obj_val)

    print(" point entre (0,1,3) et (4,5) : ", compute_weights({0, 1, 3}, {4, 5}, G))
    print(" Toute les coupes possibles de (4,5,6) : ", find_subgraphs_cut({4, 5, 6}))
    solve_decomposition(G, partition)