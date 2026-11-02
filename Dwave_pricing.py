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

    for i, j in E:
        if G.has_edge(i, j):
            w = G[i][j]["weight"]

            xi = f"x_{i}"
            xj = f"x_{j}"

            linear[xi] += w
            linear[xj] += w

            quadratic[(xi, xj)] = quadratic.get((xi, xj), 0.0) - 2 * w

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

    bqm = BinaryQuadraticModel(linear_min, quadratic_min, offset, vartype="BINARY")
    # print(bqm)
    # print(f" mu : {mu}")
    # print(f" pi : {pi}")
    #
    # Résolution
    #
    sampler = SimulatedAnnealingSampler()

    sampleset = sampler.sample(bqm, num_reads=100)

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

    return obj_val, column


from qiskit_optimization.problems import QuadraticProgram
from GAS import GAS_optimize


def gas_optimize(V, E, G, I, pi, mu, num_value_qubits=5, max_solutions=10):
    """
    Résout le pricing problem du Max-Cut par Grover Adaptive Search (GAS).

    GAS minimise -f(x), où

        f(x) =
            sum_(i,j) w_ij (x_i + x_j - 2 x_i x_j)
            - sum_i mu_i x_i
            - pi

    Retourne les 5 solutions les plus probables.

    Chaque solution est :
        {
            "obj_val": valeur de l'objectif original MAX,
            "column": dictionnaire {v: 0/1},
            "probability": probabilité
        }
    """

    # ============================================================
    # Construction de l'objectif original MAX
    # ============================================================

    linear = {i: 0.0 for i in V}
    quadratic = {}
    const = -pi

    # Contribution des arêtes
    for i, j in E:

        if G.has_edge(i, j):

            w = G[i][j]["weight"]

            linear[i] += w
            linear[j] += w

            quadratic[(i, j)] = quadratic.get((i, j), 0.0) - 2.0 * w

    # Contribution des variables d'intersection
    for i in compute_intersection_set([I, V]):
        linear[i] -= mu[i]

    # ============================================================
    # Transformation MAX -> MIN
    #
    # min -f(x)
    # ============================================================

    linear_min = {i: -value for i, value in linear.items()}

    quadratic_min = {(i, j): -value for (i, j), value in quadratic.items()}

    constant_min = -const

    # ============================================================
    # QuadraticProgram
    # ============================================================

    qp = QuadraticProgram()

    for i in V:
        qp.binary_var(name=f"x_{i}")

    linear_qp = {f"x_{i}": value for i, value in linear_min.items()}

    quadratic_qp = {
        (f"x_{i}", f"x_{j}"): value for (i, j), value in quadratic_min.items()
    }

    qp.minimize(
        constant=constant_min,
        linear=linear_qp,
        quadratic=quadratic_qp,
    )

    # ============================================================
    # GAS
    # ============================================================

    results = GAS_optimize(
        qp,
        num_value_qubits=num_value_qubits,
    )

    # ============================================================
    # Solutions les plus probables
    # ============================================================

    top_results = sorted(
        results,
        key=lambda x: x["probability"],
        reverse=True,
    )[:max_solutions]

    top_solutions = []

    for result in top_results:

        solution = result["solution"]

        # --------------------------------------------------------
        # IMPORTANT :
        # construire la colonne en utilisant l'ordre de V
        # --------------------------------------------------------

        column = {}

        for index, i in enumerate(V):

            value = solution[index]

            column[i] = int(round(value))

        # --------------------------------------------------------
        # Recalcul de l'objectif ORIGINAL
        # --------------------------------------------------------

        obj_val = 0.0

        # Contribution des arêtes
        for i, j in E:

            if G.has_edge(i, j):

                w = G[i][j]["weight"]

                obj_val += w * (column[i] + column[j] - 2 * column[i] * column[j])

        # Contribution des variables d'intersection
        for i in compute_intersection_set([I, V]):

            obj_val -= mu[i] * column[i]

        # Constante
        obj_val -= pi

        top_solutions.append(
            {
                "obj_val": obj_val,
                "column": column,
                "probability": result["probability"],
            }
        )

    return top_solutions
