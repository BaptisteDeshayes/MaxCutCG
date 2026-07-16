from dimod import BinaryQuadraticModel
from dwave.samplers import SimulatedAnnealingSampler


def compute_intersection_set(liste_ensembles):
    compteur = {}

    for ensemble in liste_ensembles:
        for element in ensemble:
            compteur[element] = compteur.get(element, 0) + 1

    # On garde les éléments présents dans au moins 2 ensembles
    return [element for element, count in compteur.items() if count >= 2]

def dwave_optimize(V, E, G, I, pi, mu):

    linear = {f"x_{i}": 0.0 for i in V}
    quadratic = {}
    const = -pi

    for (i, j) in E:
        if G.has_edge(i, j):
            w = G[i][j]["weight"]

            xi = f"x_{i}"
            xj = f"x_{j}"

            linear[xi] += w
            linear[xj] += w

            quadratic[(xi, xj)] = (
                quadratic.get((xi, xj), 0.0)
                -2* w
            )

    for i in compute_intersection_set([I, V]):
        linear[f"x_{i}"] -= mu[i]
        
    #
    # Ton problème est un MAX
    #
    # D-Wave minimise :
    # Energy = x^T Q x
    #
    # donc on change les signes
    #
    linear_min = {k: -v for k, v in linear.items()}
    quadratic_min = {k: -v for k, v in quadratic.items()}
    offset = -const

    bqm = BinaryQuadraticModel(
        linear_min,
        quadratic_min,
        offset,
        vartype="BINARY"
    )
    # print(bqm)
    # print(f" mu : {mu}")
    # print(f" pi : {pi}")
    #
    # Résolution
    #
    sampler = SimulatedAnnealingSampler()

    sampleset = sampler.sample(
        bqm,
        num_reads=100
    )

    
    best = sampleset.aggregate().first
    
    #
    # Energie du problème minimisé
    #
    energy = best.energy

    #
    # Valeur du problème original (max)
    #
    obj_val = -energy

    sol = best.sample
    column = {}
    for v in V:
        column[v] = int(sol[f"x_{v}"])
    

    return  obj_val, column