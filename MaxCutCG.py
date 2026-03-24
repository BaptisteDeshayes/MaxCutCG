'''
Generer par IA
Parse le graph d'un instance et resout le macut sur ce graphe.
Formulation 1 du pdf Bureau/MaxCut/MaxCut.pdf (je crois)
'''

import gurobipy as gp
from gurobipy import GRB
import networkx as nx
import numpy as np



def read_biqmac_sparse(path):
    """Read an instance from the BIQMAC library (sparse format) and return a NetworkX graph.

    The first line of the file contains two integers: the number of variables and the
    number of nonzero quadratic coefficients. Each following line contains three values
    ``i j w`` representing a nonzero coefficient between variables ``i`` and ``j``.
    Indices in the file are **1-based**; they are converted to **0-based** nodes in the
    returned graph. Diagonal entries (``i == j``) are stored as a node attribute named
    ``bias`` since they correspond to linear terms.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to the ``.sparse`` instance file.

    Returns
    -------
    networkx.Graph
        Undirected graph with edge weights and optional node biases.
    """
    G = nx.Graph()
    with open(path, "r") as f:
        first = f.readline().strip()
        if not first:
            raise ValueError(f"empty instance file: {path}")
        try:
            n, m = map(int, first.split())
        except Exception as ex:
            raise ValueError(f"invalid header in {path}: {first}") from ex
        G.add_nodes_from(range(n))
        for line in f:
            if not line.strip():
                continue
            parts = line.split()
            if len(parts) < 3:
                continue
            i, j, w = parts
            i = int(i) - 1
            j = int(j) - 1
            w = float(w)
            
            # accumulate weight if edge repeated
            if G.has_edge(i, j):
                G[i][j]["weight"] += w
            else:
                G.add_edge(i, j, weight=w)
    
    return G



def compute_cut_weight(G, assignment):
    """Compute the weight of the cut defined by a binary assignment.

    Parameters
    ----------
    G : networkx.Graph
        Weighted graph.
    assignment : dict[int, int]
        Mapping from node to side (0/1).

    Returns
    -------
    float
        Cut weight: sum_{(u,v) in E} w_uv * [assignment[u] != assignment[v]].
    """
    w = 0.0
    for u, v, data in G.edges(data=True):
        if assignment[u] != assignment[v]:
            w += data.get("weight", 1.0)
    return w


def heuristic_max_cut(G, n_restarts=10, seed=None):
    """Heuristic for max-cut: randomized greedy local search.

    Returns a binary assignment mapping nodes to {0, 1}.
    """
    import random

    rng = random.Random(seed)

    def compute_gain(u, assignment, current_weight):
        # gain from flipping node u
        gain = 0.0
        for v, data in G[u].items():
            w = data.get("weight", 1.0)
            if assignment[u] == assignment[v]:
                gain += w
            else:
                gain -= w
        return gain

    best = None
    best_weight = -float("inf")

    nodes = list(G.nodes())
    for _ in range(n_restarts):
        assignment = {u: rng.choice([0, 1]) for u in nodes}
        improved = True
        current_weight = compute_cut_weight(G, assignment)
        while improved:
            improved = False
            rng.shuffle(nodes)
            for u in nodes:
                gain = compute_gain(u, assignment, current_weight)
                if gain > 1e-12:
                    assignment[u] = 1 - assignment[u]
                    current_weight += gain
                    improved = True
        if current_weight > best_weight:
            best_weight = current_weight
            best = assignment.copy()

    return best


def solve_pricing_max_cut(G, mu, pi0, time_limit=10, mip_gap=1e-4):
    """Solve the pricing problem to find a cut with maximum reduced cost.

    Pricing (for k=2 clusters):
        max_w = max_{x in {0,1}^n} sum_{uv} w_uv [x_u != x_v]
    and reduced cost = max_w - sum(mu) - pi0.

    Returns
    -------
    tuple[dict[int,int], float]
        (best_assignment, reduced_cost)
    """
    n = G.number_of_nodes()

    try:
        # Build a quadratic Gurobi model for max-cut (binary variables x_u in {0,1}).
        model = gp.Model("pricing_max_cut")
        model.setParam("OutputFlag", 0)
        model.setParam("TimeLimit", time_limit)
        model.setParam("MIPGap", mip_gap)

        x = model.addVars(n, vtype=GRB.BINARY, name="x")

        # Objective: max-cut quadratic term
        cut_obj = gp.quicksum(
            data.get("weight", 1.0) * (x[u] + x[v] - 2 * x[u] * x[v])
            for u, v, data in G.edges(data=True)
        )

        # Add mu contributions (linear term) so pricing follows:
        #   max cut_obj - sum_u mu_u x_u - pi0
        mu_obj = gp.quicksum(mu.get(u, 0.0) * x[u] for u in G.nodes())

        model.setObjective(cut_obj - mu_obj, GRB.MAXIMIZE)
        model.optimize()

        if model.status not in (GRB.OPTIMAL, GRB.TIME_LIMIT, GRB.SUBOPTIMAL):
            raise RuntimeError(
                f"Pricing model did not solve to a usable solution (status {model.status})"
            )

        assignment = {u: int(x[u].X + 0.5) for u in G.nodes()}

    except gp.GurobiError as e:
        # Fall back to a heuristic when the Gurobi license or problem size is limited.
        print("[warning] Gurobi pricing failed, using heuristic max-cut: ", e)
        assignment = heuristic_max_cut(G, n_restarts=10)

    cut_weight = compute_cut_weight(G, assignment)
    reduced_cost = model.ObjVal - pi0

    return assignment, reduced_cost


def solve_master_lp(G, columns, time_limit=10):
    """Solve the master LP given a set of columns (cuts).

    In this simple formulation the only meaningful constraint is the convexity
    constraint (sum lambda_p = 1). The node-wise constraints in the textbook
    formulation are redundant for max-cut and would not affect the pricing at all.

    Parameters
    ----------
    G : networkx.Graph
        The input graph.
    columns : list[dict[int,int]]
        List of node-to-side assignments (each a full cut).

    Returns
    -------
    dict
        Duals for node constraints (mu_u) and the master sum constraint (pi0),
        plus the objective value and lambda values.
    """
    model = gp.Model("master_lp")
    model.setParam("OutputFlag", 0)
    model.setParam("TimeLimit", time_limit)

    m = len(columns)
    if m == 0:
        raise ValueError("Master must be initialized with at least one column.")

    # Compute objective coefficient for each column (its cut weight)
    col_cut_weights = [compute_cut_weight(G, col) for col in columns]

    lambdas = model.addVars(m, lb=0.0, name="lambda")

    # Convexity constraint (sum_p lambda_p = 1).
    pi0 = model.addConstr(gp.quicksum(lambdas[p] for p in range(m)) == 1.0, name="convexity")

    # Node-wise linking constraints (textbook formulation):
    #   sum_{p in P} lambda_p * (sum_{c in C} x_{u,c}^p) = 1,  for all u
    # We explicitly build the x_{u,c}^p coefficients based on the columns.
    # Each column p is a complete assignment (each node u is assigned to exactly
    # one cluster c), so x_{u,c}^p is 1 when column p assigns u to c and 0
    # otherwise.
    x_ucp = {
        (p, u, c): 1.0 if columns[p][u] == c else 0.0
        for p in range(m)
        for u in G.nodes()
        for c in (0, 1)
    }

    mu = []
    for u in G.nodes():
        mu_u = model.addConstr(
            gp.quicksum(
                lambdas[p] * x_ucp[(p, u, c)]
                for p in range(m)
                for c in (0, 1)
            )
            == 1.0,
            name=f"node_{u}",
        )
        mu.append(mu_u)

    # Objective: weighted sum of column values
    model.setObjective(gp.quicksum(col_cut_weights[p] * lambdas[p] for p in range(m)), GRB.MAXIMIZE)
    model.optimize()

    if model.status not in (GRB.OPTIMAL, GRB.TIME_LIMIT, GRB.SUBOPTIMAL):
        raise RuntimeError(f"Master LP did not solve to a usable solution (status {model.status})")

    lambda_vals = {p: lambdas[p].X for p in range(m)}
    mu_vals = {u: mu[u].Pi for u in G.nodes()}  
    pi0_val = pi0.Pi

    return {
        "lambda": lambda_vals,
        "mu": mu_vals,
        "pi0": pi0_val,
        "obj": model.ObjVal,
    }


def column_generation_max_cut(G, max_iters=20, pricing_time_limit=10, master_time_limit=10, tol=1e-6):
    """Perform a simple column generation for max-cut.

    This routine starts with two trivial initial columns (all-0 and all-1) so
    the master LP is feasible, then iteratively adds new columns found by the
    pricing problem until no column has positive reduced cost.
    """
    # initial columns: use a heuristic cut and its complement to cover all nodes
    heur = heuristic_max_cut(G, n_restarts=5)
    complement = {u: 1 - heur[u] for u in G.nodes()}
    columns = [heur, complement]

    seen = set()
    for col in columns:
        seen.add(tuple(col[u] for u in sorted(col)))

    for it in range(1, max_iters + 1):
        master = solve_master_lp(G, columns, time_limit=master_time_limit)
        print('Master LP solver , obj:', master['obj'], 'pi0:', master['pi0'], 'mu:', master['mu'])
        assignment, reduced_cost = solve_pricing_max_cut(
            G, master["mu"], master["pi0"], time_limit=pricing_time_limit
        )

        key = tuple(assignment[u] for u in sorted(assignment))
        is_new = key not in seen
        if is_new:
            seen.add(key)

        print(
            f"Iter {it}: master obj={master['obj']:.6f}, pricing reduced cost={reduced_cost:.6f}, new={is_new}"
        )

        if reduced_cost <= tol or not is_new:
            break

        columns.append(assignment)

    return {
        "columns": columns,
        "master": master,
        "last_reduced_cost": reduced_cost,
    }


if __name__ == "__main__":
    # Lire le graphe à partir d'un fichier
    G = read_biqmac_sparse("rudy_all/g05_60.1")

    result = column_generation_max_cut(G, max_iters=10, pricing_time_limit=5, master_time_limit=5)
    print("Done. Columns found:", len(result["columns"]))

    # Display the best cut found among the columns.
    columns = result["columns"]
    best_col = max(columns, key=lambda c: compute_cut_weight(G, c))
    best_weight = compute_cut_weight(G, best_col)
    print(f"Best column cut weight = {best_weight:.6f}")
    print("Best cut assignment :")
    for u in sorted(best_col):
        print(f"  node {u}: side {best_col[u]}")
    