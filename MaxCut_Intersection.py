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


DEBUG = True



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
        print(f"Variable {var.VarName} = {var.X}")
        if var.VarName.startswith("x_"):
            if var.X > 0.5 :
                cut_1.add(int(var.VarName.split("_")[-1]))
            else : 
                cut_0.add(int(var.VarName.split("_")[-1]))
                
        
    return [cut_0,cut_1]






############################################################
################
#####       Original Formulation (5.1)
################
############################################################

def solve_original_pb(G, partition):
    '''Solve de original Problem
     5.1 in LatexTest/MaxCut.pdf


     Parameters
    ----------
    G : networkx.Graph
        Graphe of the problem
    partition : list{set(int)}
        decomposition en sous graphe        
    '''


    m = gp.Model("max_cut_quadratic_with_intersection")
    if DEBUG :
        m.setParam('OutputFlag', 1)
    else :
        m.setParam('OutputFlag', 0)

    V = list(G.nodes())
    I = compute_intersection_set(partition)
    if DEBUG :
        print("I = ", I)

    # x[i,k] binary to know in wich cut is the vertice i of the subgraph k
    x = {}
    for k in range(len(partition)):
        x[k] = {}
        for i in partition[k] :
            x[k][i] = m.addVar(vtype=GRB.BINARY, name=f"x_{k}_{i}")

    # z[i] binary for vertex who are in intersection
    z = {}
    for i in I:
        z[i] = m.addVar(vtype=GRB.BINARY, name=f"z_{i}")
    
    

    # objective
    m.setObjective(
        gp.quicksum( 
            gp.quicksum(G[i][j]["weight"]*(x[k][i]+x[k][j] -2*x[k][i]*x[k][j]) 
                                 for (i,j) in list(combinations(partition[k],2)) if G.has_edge(i, j) ) 
            for k in range(len(partition))),
        GRB.MAXIMIZE
    )

    for k in range(len(partition)):
        for i in compute_intersection_set([I,partition[k]]):
            m.addConstr(
                x[k][i]  == z[i],
                name=f"intersection_of_{i}_in_{k}"
            )  

    m.optimize()

    if m.status != GRB.OPTIMAL:
        raise ValueError("No optimal solution found.")

    print("Optimal objective:", m.ObjVal)

    draw_graph(G,read_solution(m.getVars()), "solution")

    return m.objVal


############################################################
################
#####       Column Generation
################
############################################################


def pricing(G,V,I,mu,pi):
    '''
    Solve the pricing problem
    5.3 in LatexTest/MaxCut.pdf


    Parameters
    ----------
    G : networkx.Graph
        Graphe of the problem
    V : set(int)
        set on the vertice in the subgraphe k
    I : set(int)
        set ont he vertice in the graphe who are in many subgraph
    mu : dict int -> float
        value of duals variables mu
    pi : float
        value of dual variable pi  

    Output
    ----------
    column : dict 
        Mapping node -> {0,1} indicating the cut assignment.
    '''


    pricing = gp.Model("pricing_problem")
    if DEBUG :
        pricing.setParam('OutputFlag', 1)
    else :
        pricing.setParam('OutputFlag', 0)

    x = {}
    for i in V:
        x[i] = pricing.addVar(vtype=GRB.BINARY, name=f"x_{i}")

    pricing.setObjective(
        gp.quicksum(G[i][j]["weight"]*(x[i]+x[j]-2*x[i]*x[j]) for (i,j) in list(combinations(V,2)) if G.has_edge(i, j))
        - gp.quicksum(mu[i]*x[i] for i in compute_intersection_set([I,V]))
        - pi,
        GRB.MAXIMIZE
    )


    pricing.optimize()

    if pricing.status != GRB.OPTIMAL:
        raise ValueError("No optimal solution found.")

    if DEBUG:
        print("Optimal objective:", pricing.ObjVal)

    column = {}
    for v in pricing.getVars() :
        column[int(v.VarName.split("_")[-1])]= v.X


    if DEBUG:
        print("pricing solution : ",column)

    return pricing.objVal, column
    






############################################################
################
#####       Main
################
############################################################

if __name__ == "__main__":
    G = create_test_graph()
    
    print("Test graph created with vertices:", list(G.nodes()))

    if DEBUG:
        print("Edges with weights:")
        for u, v, data in G.edges(data=True):
            print(f"  ({u}, {v}): {data['weight']}")

    #Sous graphes
    partition = [{1, 2, 3, 0}, {3, 0, 4, 5, 6}]  

    draw_graph(G, partition)  

    solve_original_pb(G,partition)


    print("_"*60)

    pricing(G,{1,2,3,4},{3},{3:1},2)
    

    