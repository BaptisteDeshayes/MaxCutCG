import numpy as np
from itertools import combinations
import networkx as nx
from qiskit_optimization import QuadraticProgram
from qiskit_optimization.converters import QuadraticProgramToQubo
from scipy.optimize import linprog
import matplotlib
import matplotlib.pyplot as plt
import colorsys
import gurobipy as gp
from gurobipy import GRB
import Partitioning
import random
import MaxCut_Intersection
import sys
import os
import csv
from tqdm import tqdm
import time
import kahip_test
import GAS
import Dwave_pricing
import pandas as pd

DEBUG = False


############################################################
################
#####       Utils
################
############################################################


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


def generate_palette(n):
    palette = []
    for i in range(n):
        h = i / n
        s = 0.7
        v = 0.9
        r, g, b = colorsys.hsv_to_rgb(h, s, v)
        palette.append((int(r * 255), int(g * 255), int(b * 255)))
    return palette


def compute_intersection_set(liste_ensembles):
    compteur = {}

    for ensemble in liste_ensembles:
        for element in ensemble:
            compteur[element] = compteur.get(element, 0) + 1

    # On garde les éléments présents dans au moins 2 ensembles
    return [element for element, count in compteur.items() if count >= 2]


def draw_graph_solution(solution):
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

    draw_graph(partition, "solution.png")


def draw_graph(partition=None, filename=None):
    """Draw the graph (optionally colored by partition) and save or show it.

    Parameters
    ----------
    G : networkx.Graph
        Graph to draw.
    partition : List[set(int)]
        execmple : [{1, 2, 3, 0}, {3, 0, 4, 5}, {6,2}]

    """

    pos = nx.spring_layout(G, seed=42)
    if partition is None:
        node_colors = "lightblue"
    else:
        nb_node = len(G.nodes())
        node_colors = [None] * nb_node  # Initialize RGB lists
        palette = generate_palette(len(partition))
        for i, p in enumerate(partition):
            for v in p:
                if node_colors[v] != None:
                    node_colors[v] = (68, 68, 68)
                else:
                    node_colors[v] = palette[i]  # Assign color to node v
                if DEBUG:
                    print(f"Node {v} in partition {i} with color {node_colors[v]}")

        # node_colors = []
        # for i, p in enumerate(partition):

        #     node_colors.extend([palette[i]] * len(p))

        node_colors = [(r / 255, g / 255, b / 255) for (r, g, b) in node_colors]

    nx.draw(
        G,
        pos,
        with_labels=True,
        node_color=node_colors,
        edge_color="gray",
        node_size=600,
    )
    edge_labels = nx.get_edge_attributes(G, "weight")
    if edge_labels:
        nx.draw_networkx_edge_labels(G, pos, edge_labels=edge_labels)

    # If running in a headless environment (Agg backend), save the figure to a file.
    backend = matplotlib.get_backend().lower()
    if "agg" in backend:
        out_path = filename or "graph.png"
        plt.savefig(out_path, dpi=150, bbox_inches="tight")
        plt.close()
        if DEBUG:
            print(
                f"Graph saved to {out_path} (backend={backend}). Open it with an image viewer to see it."
            )
    else:
        plt.show()
        plt.close()


def create_random_graph(n_vertices=7, seed=None, max_weight=10, edge_prob=0.3):
    """
    Create a random graph with n_vertices.

    Parameters:
    - n_vertices: nombre de nœuds
    - seed: pour la reproductibilité
    - max_weight: poids maximum des arêtes
    - edge_prob: probabilité qu'une arête existe entre deux nœuds
    """
    random.seed(seed)
    G = nx.Graph()
    G.add_nodes_from(range(n_vertices))

    # Ajouter des arêtes aléatoires
    for i in range(n_vertices):
        for j in range(i + 1, n_vertices):
            if random.random() < edge_prob:
                weight = random.randint(1, max_weight)
                G.add_edge(i, j, weight=weight)

    return G


############################################################
################
#####       Column Generation
################
############################################################


def compute_cost(V, E, x):
    """
    Add a column to the master problem

    Parameters
    ----------
    V : set{int}
        nodes of the subraph who correspond to the column x
    E : set{(int,int)}
        edges of the subgraphe who correspond to the column x
    x : dict
        Mapping node -> {0,1}, the column to compute

    """

    cost = sum(
        G[i][j]["weight"] * (x[i] + x[j] - 2 * x[i] * x[j])
        for (i, j) in E
        if G.has_edge(i, j)
    )

    if DEBUG:
        print(f"compute_cost for column {x} with V={V} and E={E} : {cost}")

    return cost


def add_column(it, k, x):
    """
    Add a column to the master problem

    Parameters
    ----------
    it : int
        nmber of the iteartion of the CG (the p in the model)
    k : int
        number of the subgraphe compute
    x : dict
        Mapping node -> {0,1} the column to add

    """

    if DEBUG:
        print(f"Debut du add_column it {it}, k {k}, column : {x}")

    col = gp.Column()

    # link constraint
    for i, val in x.items():

        if i in intersections[k] and val != 0:
            col.addTerms(val, intersections[k][i])

    # convexity
    col.addTerms(1.0, convexity[k])

    cost = compute_cost(node_partition[k], edge_partition[k], x)

    var = master.addVar(
        lb=0, ub=1, obj=cost, vtype=GRB.CONTINUOUS, column=col, name=f"lambda_{k}_{it}"
    )

    if DEBUG:
        print(f"Fin du add_column")

    columns[f"lambda_{k}_{it}"] = {"k": k, "it": it, "x": x}

    return var


def pricing(V, E, mu, pi, nb_call, solver="gurobi"):
    """
    Résout le problème de pricing.

    solver :
        - "gurobi"
        - "dwave"
        - "gas"

    Pour GAS :
        - retourne toutes les solutions positives parmi les 5
          solutions les plus probables ;
        - appelle Gurobi uniquement si aucune solution positive
          n'a été trouvée.
    """

    if solver == "gurobi":

        nb_call[1] += 1

        pricing_model = gp.Model("pricing_model_problem")

        if DEBUG:
            pricing_model.setParam("OutputFlag", 1)
        else:
            pricing_model.setParam("OutputFlag", 0)

        x = {}

        for i in V:
            x[i] = pricing_model.addVar(vtype=GRB.BINARY, name=f"x_{i}")

        pricing_model.setObjective(
            gp.quicksum(
                G[i][j]["weight"] * (x[i] + x[j] - 2 * x[i] * x[j])
                for (i, j) in E
                if G.has_edge(i, j)
            )
            - gp.quicksum(mu[i] * x[i] for i in compute_intersection_set([I, V]))
            - pi,
            GRB.MAXIMIZE,
        )

        pricing_model.optimize()

        if pricing_model.status != GRB.OPTIMAL:
            raise ValueError("No optimal solution found.")

        column = {}

        for v in pricing_model.getVars():
            column[int(v.VarName.split("_")[-1])] = v.X

        return [(pricing_model.ObjVal, column)]

    # ============================================================
    # DWAVE
    # ============================================================

    elif solver == "dwave":

        nb_call[0] += 1

        obj_val, column = Dwave_pricing.dwave_optimize(V, E, G, I, pi, mu)

        if obj_val <= 1e-8:

            return pricing(V, E, mu, pi, nb_call, solver="gurobi")

        return [(obj_val, column)]

    # ============================================================
    # GAS
    # ============================================================

    elif solver == "gas":

        nb_call[0] += 1

        # GAS retourne les 5 solutions les plus probables
        top_solutions = Dwave_pricing.gas_optimize(
            V, E, G, I, pi, mu, max_solutions=nb_sol
        )

        # --------------------------------------------------------
        # Garder TOUTES les solutions positives
        # --------------------------------------------------------

        positive_solutions = [
            (solution["obj_val"], solution["column"])
            for solution in top_solutions
            if solution["obj_val"] > 1e-8
        ]

        # --------------------------------------------------------
        # Au moins une solution positive trouvée par GAS
        # --------------------------------------------------------

        if positive_solutions:
            return positive_solutions

        # --------------------------------------------------------
        # Aucune solution positive :
        # appel à Gurobi
        # --------------------------------------------------------

        return pricing(V, E, mu, pi, nb_call, solver="gurobi")

    else:

        raise ValueError(
            f"Solver inconnu : {solver}. " f"Choisir parmi 'gurobi', 'dwave' ou 'gas'."
        )


############################################################
################
#####       Main
################
############################################################
if DEBUG:
    print("Debut du main ")

# G = create_random_graph(n_vertices=10, seed= 4, max_weight=10, edge_prob=0.5)


print(gp.gurobi.version())


if len(sys.argv) < 4:
    print("Usage: python ColumnGeneration.py " "<instance> <size_max> <solver>")
    print("solver = gurobi | dwave | gas | optional options")
    sys.exit(1)

instance_path = sys.argv[1]
size_max = int(sys.argv[2])
solver = sys.argv[3].lower()

if solver not in ["gurobi", "dwave", "gas"]:
    raise ValueError(
        f"Solver inconnu : {solver}. " "Choisir parmi gurobi, dwave ou gas."
    )

if len(sys.argv) > 4:
    csv_file = sys.argv[4]
else:
    csv_file = "results.csv"

if len(sys.argv) > 5:
    nb_sol = int(sys.argv[5])
else:
    nb_sol = 5
instance_name = os.path.basename(instance_path)

print(f"Instance : {instance_name}")
print(f"Max size : {size_max}")
print(f"Pricing solver : {solver}")


G = read_biqmac_sparse(instance_path)

if DEBUG:
    print("Graphe creer ")
    draw_graph()


# result = Partitioning.greedy_edge_partition_with_overlap_limit(G, k=size_max, max_usage=G.number_of_nodes(), verbose=DEBUG)

result = kahip_test.full_partition(G, max_size=size_max, verbose=DEBUG)
# if not result["success"]:
#     #appel deuxieme greedy sans contrainte dure
#     result = Partitioning.greedy_edge_partition_with_overlap_limit(G, k=size_max, max_usage=G.number_of_nodes(), verbose=DEBUG)


node_partition, edge_partition, max_node_usage = (
    result["subgraphs"],
    result["partitions_edges"],
    result["max_usage"],
)

if DEBUG:
    for i in range(len(node_partition)):
        print(
            f"Subgraph {i} : {len(node_partition[i])} nodes, {len(edge_partition[i])} edges"
        )
        print(f"  -> nodes : {node_partition[i]}")
        print(f"  -> edges : {edge_partition[i]}")

# Partitioning.visualize_partitions(G, node_partition, edge_partition)

print(
    f"Partitioning done : {len(node_partition)} subgraphs, Nbr edges in partition : {sum(len(e) for e in edge_partition)}, max node usage : {max_node_usage}"
)

I = compute_intersection_set(node_partition)


nb_edge_in_partition = 0
for k in edge_partition:
    for i, j in k:
        nb_edge_in_partition = nb_edge_in_partition + 1


nb_intersections = 0
for k in I:
    for sub in node_partition:
        if k in sub:
            nb_intersections = nb_intersections + 1


if DEBUG:
    print("Partition et intesection ecrite ")

# draw_graph(node_partition, "graphe_with_partition")
if DEBUG:
    print("Graphe dessiné \n")
    print("-" * 60)


############################################################
################
#####       CG intialisation
################
############################################################

columns = {}
master = gp.Model("master_problem")
master.ModelSense = GRB.MAXIMIZE

if DEBUG:
    master.setParam("OutputFlag", 1)
else:
    master.setParam("OutputFlag", 0)

if DEBUG:
    print("Création du master problem")

# z[i] Binary for vertice who are in intersection
z = {}
for i in I:
    z[i] = master.addVar(
        lb=0, ub=1, vtype=GRB.CONTINUOUS, name=f"z_{i}"
    )  # maybe fixe in binary

if DEBUG:
    print("Variables z créé")

# constraints

# intesection contrainte
intersections = {}

# sum lambda = 1
convexity = {}

for k in range(len(node_partition)):
    convexity[k] = master.addConstr(0 == 0, name=f"conv_{k}")
    intersections[k] = {}

    for i in compute_intersection_set([I, node_partition[k]]):
        intersections[k][i] = master.addConstr(0 == -z[i], name=f"link_{k}_{i}")

if DEBUG:
    print("Contraintes créées")

master.update()


if DEBUG:
    print("master probleme vide creer \n")

# first column for the CG
for k in range(len(node_partition)):
    x = {}
    for i in node_partition[k]:
        x[i] = 1.0

    add_column(0, k, x)


master.update()

for k in range(len(node_partition)):
    convexity[k].RHS = 1

master.update()


if DEBUG:
    print("Colonnes initiales ajoutées \n")
    print("-" * 60)

############################################################
################
#####       CG main body
################
############################################################
# nb_quantum_call [0] nb_classical_call [1]
nb_call = [0, 0]

start_cg = time.time()

stop = False
list_stop = [False] * len(node_partition)
it = 0
print("Begin of the CG", flush=True)
while not stop:
    it += 1

    if it % 10 == 0:

        print(
            "-" * 20,
            f"it : {it} || solution : {obj}",
            "-" * 20,
            flush=True,
        )

    stop = True

    if DEBUG:
        master.write("master.lp")

    master.optimize()

    # ============================================================
    # Duals
    # ============================================================

    mu = {
        k: {i: intersections[k][i].Pi for i in intersections[k]}
        for k in range(len(intersections))
    }

    pi = {k: convexity[k].Pi for k in range(len(node_partition))}

    # ============================================================
    # Pricing problems
    # ============================================================

    for k in range(len(node_partition)):

        if not list_stop[k]:

            solutions = pricing(
                node_partition[k],
                edge_partition[k],
                mu[k],
                pi[k],
                nb_call,
                solver=solver,
            )

            # ====================================================
            # Ajouter toutes les colonnes positives
            # ====================================================

            if DEBUG:
                print(
                    f"Subgraphe {k} : " f"{len(solutions)} colonne(s) positive(s)",
                    flush=True,
                )

            if solutions:

                for red_cost, new_col in solutions:

                    if DEBUG:
                        print("x : ", new_col, " red_cost = ", red_cost, flush=True)

                    if red_cost > 1e-8:
                        add_column(it, k, new_col)
                        stop = False

                list_stop[k] = all(red_cost <= 1e-8 for red_cost, _ in solutions)
                if list_stop[k] == True:
                    print(f"Subgraphe {k} closed", flush=True)

            else:
                list_stop[k] = True
                print(f"Subgraphe {k} closed", flush=True)

    # ============================================================
    # Mise à jour
    # ============================================================

    obj = master.ObjVal
    n_open = sum(not x for x in list_stop)
    n_total = len(list_stop)

    print(f"obj : {obj} || subproblem close : {n_total-n_open}/{n_total}", flush=True)

    master.update()

end_CG = time.time()

print("-" * 25, " Solution ", "-" * 25)

obj_cg = master.ObjVal

print(f"Instance : {instance_name}")
print(f"Number of edges in the partition : {nb_edge_in_partition}")
print(f"Number of intersections : {nb_intersections}")
print(f"Max node usage in partition : {max_node_usage} \n")


print(f"obj CG : {obj_cg} ({end_CG - start_cg:.2f} s)")
print(
    f"Nb it : {it}, with {nb_call[0]} pricing solved by quantum and {nb_call[1]} by classical solver \n"
)


new_relax_cont = MaxCut_Intersection.solve_new_pb_relaxation(
    G, node_partition, edge_partition
)
new_relax_conv = MaxCut_Intersection.solve_new_pb_convexe(
    G, node_partition, edge_partition
)
max_cut_linear_relax = MaxCut_Intersection.solve_max_cut_quadratic_linear_relax(G)
max_cut_convex_relax = MaxCut_Intersection.solve_max_cut_quadratic_convex_relax(G)
max_cut_sdp_relax = 0  # MaxCut_Intersection.solve_max_cut_sdp_relax_mosek(G)


# optimal = MaxCut_Intersection.solve_original_pb(G,node_partition,edge_partition)


print(f"Relaxation continue (new formulation 5.1) : {new_relax_cont}")
print(f"Relaxation convexe (new formulation 5.1) : {new_relax_conv}")
print(f"Relaxation linéaire (formulation originale 1.1) : {max_cut_linear_relax}")
print(f"Relaxation convexe (formulation originale 1.1) : {max_cut_convex_relax}")
print(f"Relaxation SDP (formulation originale 1.1) : {max_cut_sdp_relax}")
# print("Optimal :", optimal)


columns = [
    "instance",
    "density",
    "cg_value",
    "iterations",
    "quantum_call",
    "classic_call",
    "time (s)",
    "nbr_execution",
    "nbr_subgraphe",
    "nbr_intersection_constr",
    "size_max",
    "max_usage",
    "new_linear_relax",
    "new_relax_conv",
    "max_cut_linear_relax",
    "max_cut_convex_relax",
    "max_cut_sdp_relax",
]

new_row = {
    "instance": instance_name,
    "density": round(len(G.edges()) / (len(G.nodes()) * len(G.nodes())), 2),
    "cg_value": round(obj_cg, 2),
    "iterations": it,
    "quantum_call": nb_call[0],
    "classic_call": nb_call[1],
    "time (s)": round(end_CG - start_cg, 2),
    "nbr_execution": 1,
    "nbr_subgraphe": len(node_partition),
    "nbr_intersection_constr": nb_intersections,
    "size_max": size_max,
    "max_usage": max_node_usage,
    "new_linear_relax": round(new_relax_cont, 2),
    "new_relax_conv": round(new_relax_conv, 2),
    "max_cut_linear_relax": round(max_cut_linear_relax, 2),
    "max_cut_convex_relax": round(max_cut_convex_relax, 2),
    "max_cut_sdp_relax": round(max_cut_sdp_relax, 2),
}

if os.path.exists(csv_file):
    df = pd.read_csv(csv_file)
else:
    df = pd.DataFrame(columns=columns)

if instance_name in df["instance"].values:

    idx = df.index[df["instance"] == instance_name][0]

    n = df.loc[idx, "nbr_execution"]

    # Mise à jour des moyennes
    for col in ["iterations", "quantum_call", "classic_call", "time (s)"]:
        df[col] = df[col].astype(float)
        old = df.loc[idx, col]
        new = new_row[col]
        df.loc[idx, col] = (old * n + new) / (n + 1)

    # Nombre d'exécutions
    df.loc[idx, "nbr_execution"] = n + 1

    # Les autres valeurs sont remplacées par les dernières obtenues
    for col in [
        "density",
        "cg_value",
        "nbr_subgraphe",
        "nbr_intersection_constr",
        "size_max",
        "max_usage",
        "new_linear_relax",
        "new_relax_conv",
        "max_cut_linear_relax",
        "max_cut_convex_relax",
        "max_cut_sdp_relax",
    ]:
        df.loc[idx, col] = new_row[col]

else:
    df = pd.concat([df, pd.DataFrame([new_row])], ignore_index=True)

df.to_csv(csv_file, index=False)
