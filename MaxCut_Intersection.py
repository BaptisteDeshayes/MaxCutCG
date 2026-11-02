'''
Code de la formulation quadratique du maxcut avec intersection de sous graphe pour lié les differents sous grpahe lors de la generation de colonne.
Les intersection sont obligatoire sans quoi la generation de colonne est IPP (donc inutile).
Model 5 dans LatexTest/MaxCut.pdf 
'''


import numpy as np
from itertools import combinations
import networkx as nx
from scipy.optimize import linprog
import matplotlib
import matplotlib.pyplot as plt
import colorsys
import gurobipy as gp
from gurobipy import GRB
import random
import cvxpy as cp
import numpy as np


DEBUG = False



############################################################
################
#####       Utils
################
############################################################


def generate_palette(n):
    palette = []
    for i in range(n):
        h = i / n
        s = 0.7
        v = 0.9
        r, g, b = colorsys.hsv_to_rgb(h, s, v)
        palette.append((int(r*255), int(g*255), int(b*255)))
    return palette

def compute_intersection_set(liste_ensembles):
    compteur = {}

    for ensemble in liste_ensembles:
        for element in ensemble:
            compteur[element] = compteur.get(element, 0) + 1

    # On garde les éléments présents dans au moins 2 ensembles
    return [element for element, count in compteur.items() if count >= 2]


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

    print("Solution partition:", partition)

    draw_graph(G, partition, "solution.png")



def draw_graph(G, partition=None, filename=None):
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
                if node_colors[v] != None :
                    node_colors[v] = (68,68,68)
                else :
                    node_colors[v] = palette[i]  # Assign color to node v
                if DEBUG:
                    print(f"Node {v} in partition {i} with color {node_colors[v]}")
                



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
        if DEBUG:
            print(f"Graph saved to {out_path} (backend={backend}). Open it with an image viewer to see it.")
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


def read_solution(sol):
    '''
    read a solution of gurobi and return a partition

    Parameters
    ----------
    sol : List[Var]
        values of the variables given by gurobi after resolution


    Output
    ----------
    solution : Liste[set{int}]
        two set who determine wich node is in the first node or the second
    '''
    cut_0 = set()
    cut_1 = set()
    for var in sol:
        if DEBUG:
            print(f"Variable {var.VarName} = {var.X}")
        if var.VarName.startswith("x_"):
            if var.X > 0.5 :
                cut_1.add(int(var.VarName.split("_")[-1]))
            else : 
                cut_0.add(int(var.VarName.split("_")[-1]))
                
        
    return [cut_0,cut_1]


############################################################
################
#####       Original Formulation (1.1)
################
############################################################

def solve_max_cut_quadratic_linear_relax(G):
    '''Solve the original Problem (1.1)
     1.1 in LatexTest/MaxCut.pdf


     Parameters
    ----------
    G : networkx.Graph
        Graphe of the problem
    '''


    m = gp.Model("max_cut_quadratic")
    if DEBUG :
        m.setParam('OutputFlag', 1)
    else :
        m.setParam('OutputFlag', 0)
    m.setParam("Heuristics", 0)
    m.setParam("Presolve", 0)
    m.setParam("PreQLinearize", 2)# 1 ou 2 pour lineariser
    m.setParam("Cuts", 0)
    m.setParam("NodeLimit", 0)

    x = {}
    for i in G.nodes():
        x[i] = m.addVar(vtype=GRB.BINARY, name=f"x_{i}")

    # objective
    m.setObjective(
        gp.quicksum(G[i][j]["weight"]*(x[i]+x[j] -2*x[i]*x[j]) for i, j in G.edges()),
        GRB.MAXIMIZE
    )

    m.optimize()



    if m.status == GRB.OPTIMAL:

        return m.objVal
    else:
        return m.ObjBound




def solve_max_cut_quadratic_convex_relax(G):
    '''Solve the original Problem (1.1)
     1.1 in LatexTest/MaxCut.pdf


     Parameters
    ----------
    G : networkx.Graph
        Graphe of the problem
    '''


    m = gp.Model("max_cut_quadratic")
    if DEBUG :
        m.setParam('OutputFlag', 1)
    else :
        m.setParam('OutputFlag', 0)
    m.setParam("Heuristics", 0)
    m.setParam("Presolve", 0)
    m.setParam("PreQLinearize", 0)# 0 pour convexifier
    m.setParam("Cuts", 0)
    m.setParam("NodeLimit", 0)

    x = {}
    for i in G.nodes():
        x[i] = m.addVar(vtype=GRB.BINARY, name=f"x_{i}")

    # objective
    m.setObjective(
        gp.quicksum(G[i][j]["weight"]*(x[i]+x[j] -2*x[i]*x[j]) for i, j in G.edges()),
        GRB.MAXIMIZE
    )

    m.optimize()


    if m.status == GRB.OPTIMAL:

        return m.objVal
    else:
        return m.ObjBound





def solve_max_cut_sdp_relax_mosek(G, verbose=False, max_time=100):
    n = len(G.nodes())
    nodes = list(G.nodes())
    index = {node: i for i, node in enumerate(nodes)}

    # Weight matrix
    W = np.zeros((n, n))
    for i, j in G.edges():
        w = G[i][j]["weight"]
        W[index[i], index[j]] = w
        W[index[j], index[i]] = w

    X = cp.Variable((n, n), symmetric=True)

    obj = cp.sum(cp.multiply(W, (1 - X))) / 4

    constraints = [
        cp.diag(X) == 1,
        X >> 0
    ]

    prob = cp.Problem(cp.Maximize(obj), constraints)

    try:
        mosek_params = {
            "MSK_DPAR_INTPNT_CO_TOL_REL_GAP": 1e-8,
            "MSK_DPAR_INTPNT_CO_TOL_PFEAS": 1e-8,
            "MSK_DPAR_INTPNT_CO_TOL_DFEAS": 1e-8,
            "MSK_IPAR_PRESOLVE_USE": 0,
        }

        # Limite de temps (très utile contre explosion RAM)
        if max_time is not None:
            mosek_params["MSK_DPAR_OPTIMIZER_MAX_TIME"] = max_time

        prob.solve(
            solver=cp.MOSEK,
            verbose=verbose,
            mosek_params=mosek_params
        )

        # Vérifier statut
        if prob.status not in ["optimal", "optimal_inaccurate"]:
            return 0

        if prob.value is None or np.isnan(prob.value):
            return 0

        return prob.value

    except Exception as e:
        # Ici tu attrapes crash mémoire / solver kill
        if verbose:
            print("Solve failed:", e)
        return 0




############################################################
################
#####       New Formulation (5.1)
################
############################################################

def solve_new_pb(G, V, E):
    '''Solve the new Problem (5.1)
     5.1 in LatexTest/MaxCut.pdf


     Parameters
    ----------
    G : networkx.Graph
        Graphe of the problem
    V : list{set(int)}
        Vertices of each subgraph
    E : list{set(int)}
        edges of each subgraph        
    '''


    m = gp.Model("max_cut_quadratic_with_intersection")
    if DEBUG :
        m.setParam('OutputFlag', 1)
    else :
        m.setParam('OutputFlag', 0)

    I = compute_intersection_set(V)
    if DEBUG :
        print("I = ", I)

    # x[k][i] binary to know in wich cut is the vertice i of the subgraph k
    x = {}
    
    for k in range(len(V)):
        x[k] = {}
        for i in V[k] :
            x[k][i] = m.addVar(vtype=GRB.BINARY, name=f"x_{k}_{i}")

    # z[i] binary for vertex who are in intersection
    z = {}
    for i in I:
        z[i] = m.addVar(vtype=GRB.BINARY, name=f"z_{i}")
    
    

    # objective
    m.setObjective(
        gp.quicksum( 
            gp.quicksum(G[i][j]["weight"]*(x[k][i]+x[k][j] -2*x[k][i]*x[k][j]) 
                                 for (i,j) in E[k] if G.has_edge(i, j) ) 
            for k in range(len(V))),
        GRB.MAXIMIZE
    )

    for k in range(len(V)):
        for i in compute_intersection_set([I,V[k]]):
            m.addConstr(
                x[k][i]  == z[i],
                name=f"intersection_of_{i}_in_{k}"
            )  

    m.optimize()

    if m.status != GRB.OPTIMAL:
        raise ValueError("No optimal solution found.")

    #print("Optimal objective:", m.ObjVal)

    draw_graph(G,read_solution(m.getVars()), "solution")

    return m.objVal
   

    


def solve_new_pb_relaxation(G, V, E):
    '''Solve de original Problem
     5.1 in LatexTest/MaxCut.pdf


     Parameters
    ----------
    G : networkx.Graph
        Graphe of the problem
    V : list{set(int)}
        Vertices of each subgraph
    E : list{set(int)}
        edges of each subgraph        
    '''


    m = gp.Model("max_cut_quadratic_with_intersection")
    if DEBUG :
        m.setParam('OutputFlag', 1)
    else :
        m.setParam('OutputFlag', 0)
    m.setParam("Heuristics", 0)
    m.setParam("Presolve", 0)
    m.setParam("PreQLinearize", 2)# 1 ou 2 pour lineariser
    m.setParam("Cuts", 0)
    m.setParam("NodeLimit", 0)
    
    

    I = compute_intersection_set(V)
    if DEBUG :
        print("I = ", I)

    

    # x[k][i] binary to know in wich cut is the vertice i of the subgraph k
    x = {}
    
    for k in range(len(V)):
        x[k] = {}
        for i in V[k] :
            x[k][i] = m.addVar(lb=0, ub=1, vtype=GRB.BINARY, name=f"x_{k}_{i}")

    # z[i] binary for vertex who are in intersection
    z = {}
    for i in I:
        z[i] = m.addVar(lb=0, ub=1, vtype=GRB.BINARY, name=f"z_{i}")
    
    

    # objective
    m.setObjective(
        gp.quicksum( 
            gp.quicksum(G[i][j]["weight"]*(x[k][i]+x[k][j] -2*x[k][i]*x[k][j]) 
                                 for (i,j) in E[k] if G.has_edge(i, j) ) 
            for k in range(len(V))),
        GRB.MAXIMIZE
    )

    for k in range(len(V)):
        for i in compute_intersection_set([I,V[k]]):
            m.addConstr(
                x[k][i]  == z[i],
                name=f"intersection_of_{i}_in_{k}"
            )  


    m.optimize()

    

    # if m.status != GRB.OPTIMAL:
    #     raise ValueError("No optimal solution found.")

    #print("Optimal objective:", m.ObjVal)

    #draw_graph(G,read_solution(m.getVars()), "solution")

    if m.status == GRB.OPTIMAL:

        return m.objVal
    else:
        return m.ObjBound
   


    




def solve_new_pb_convexe(G, V, E):
    '''Solve de original Problem
     5.1 in LatexTest/MaxCut.pdf


     Parameters
    ----------
    G : networkx.Graph
        Graphe of the problem
    V : list{set(int)}
        Vertices of each subgraph
    E : list{set(int)}
        edges of each subgraph        
    '''


    m = gp.Model("max_cut_quadratic_with_intersection")
    if DEBUG :
        m.setParam('OutputFlag', 1)
    else :
        m.setParam('OutputFlag', 0)
    m.setParam("Heuristics", 0)
    m.setParam("Presolve", 0)
    m.setParam("PreQLinearize",0) # 0 pour convexifier
    m.setParam("Cuts", 0)
    m.setParam("NodeLimit", 0)
    
    

    I = compute_intersection_set(V)
    if DEBUG :
        print("I = ", I)

    # x[k][i] binary to know in wich cut is the vertice i of the subgraph k
    x = {}
    
    for k in range(len(V)):
        x[k] = {}
        for i in V[k] :
            x[k][i] = m.addVar(lb=0, ub=1, vtype=GRB.BINARY, name=f"x_{k}_{i}")

    # z[i] binary for vertex who are in intersection
    z = {}
    for i in I:
        z[i] = m.addVar(lb=0, ub=1, vtype=GRB.BINARY, name=f"z_{i}")
    
    

    # objective
    m.setObjective(
        gp.quicksum( 
            gp.quicksum(G[i][j]["weight"]*(x[k][i]+x[k][j] -2*x[k][i]*x[k][j]) 
                                 for (i,j) in E[k] if G.has_edge(i, j) ) 
            for k in range(len(V))),
        GRB.MAXIMIZE
    )

    for k in range(len(V)):
        for i in compute_intersection_set([I,V[k]]):
            m.addConstr(
                x[k][i]  == z[i],
                name=f"intersection_of_{i}_in_{k}"
            )  


    m.optimize()

    

    # if m.status != GRB.OPTIMAL:
    #     raise ValueError("No optimal solution found.")

    #print("Optimal objective:", m.ObjVal)

    #draw_graph(G,read_solution(m.getVars()), "solution")

    if m.status == GRB.OPTIMAL:

        return m.objVal
    else:
        return m.ObjBound