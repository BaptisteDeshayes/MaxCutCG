# MaxCut Column Generation

This project solves weighted Max-Cut instances using column generation. It partitions the graph into smaller subgraphs, builds a restricted master problem, and repeatedly solves pricing problems to add improving columns.

## Reference

This repository contains the code developed for the research article:

**"Decomposition for Binary Quadratic Problems: Combining Exact and Quantum Methods"** ([arXiv:2612.07700](https://arxiv.org/abs/2612.07700)).

The article is authored by:

- **Baptiste Deshayes** — Laboratoire d'Informatique de Paris Nord (LIPN), Université Sorbonne Paris Nord ([deshayes@lipn.univ-paris13.fr](mailto:deshayes@lipn.univ-paris13.fr)).
- **Silvia Di Gregorio** — Laboratoire d'Informatique de Paris Nord (LIPN), Université Sorbonne Paris Nord ([digregorio@lipn.univ-paris13.fr](mailto:digregorio@lipn.univ-paris13.fr)).
- **Lucas Létocart** — Laboratoire d'Informatique de Paris Nord (LIPN), Université Sorbonne Paris Nord ([letocart@lipn.univ-paris13.fr](mailto:letocart@lipn.univ-paris13.fr)).

If you use this code in your research, please cite the associated article.

## How it works

For a graph \(G=(V,E)\) with edge weights \(w_{ij}\), a cut is represented by binary variables \(x_i\). An edge contributes to the cut when its endpoints are assigned to opposite sides:

\[
w_{ij}(x_i + x_j - 2x_ix_j)
\]

The implementation follows these main steps:

1. Read a sparse graph instance.
2. Partition the graph using `kahip_test.full_partition`.
3. Identify vertices shared by multiple subgraphs.
4. Initialize and solve a restricted master problem with Gurobi.
5. Solve one pricing problem per open subgraph and add columns with positive reduced cost.
6. Stop when no subgraph produces a positive reduced-cost column.
7. Compute and report additional relaxation values and append results to a CSV file.

The master problem is a linear relaxation: its `lambda` and intersection `z` variables are continuous.

## Requirements

The script imports the following Python packages:

- NumPy
- NetworkX
- Qiskit Optimization
- SciPy
- Matplotlib
- Gurobi (`gurobipy`) and a working Gurobi license
- pandas
- tqdm

It also imports project-specific modules:

- `Partitioning`
- `MaxCut_Intersection`
- `kahip_test`
- `GAS`
- `Dwave_pricing`

These modules must be available to Python, typically in the project directory. The selected pricing backend may require additional setup: for example, D-Wave access credentials for a D-Wave service.

Install the external packages in your environment as needed. Package versions are not pinned by this project.

## Input format

The input is a sparse text file. Its first line contains the number of vertices and the number of listed coefficients:

~~~text
<number_of_vertices> <number_of_coefficients>
~~~

Each following non-empty line contains two **1-based** vertex indices and a weight:

~~~text
<vertex_i> <vertex_j> <weight>
~~~

Example:

~~~text
4 4
1 2 3
1 4 1.5
2 3 2
3 4 5
~~~

The parser converts vertex indices to zero-based indices and accumulates repeated edges. The header’s coefficient count is read but not validated. Use edges with distinct endpoints; self-loop entries do not contribute to the cut under the objective used by this program.

## Usage

From the project directory, run:

~~~bash
python ColumnGeneration.py <instance> <size_max> <solver> [csv_file] [nb_sol]
~~~

Arguments:

- `instance`: path to the sparse input file.
- `size_max`: maximum subgraph size passed to the partitioning routine.
- `solver`: pricing backend: `gurobi`, `dwave`, or `gas`.
- `csv_file` (optional): results CSV path. Defaults to `results.csv`.
- `nb_sol` (optional): number of solutions requested by the GAS pricing routine. Defaults to `5`. To provide this argument, also provide `csv_file`.

Examples:

~~~bash
python ColumnGeneration.py instances/example.sparse 20 gurobi
python ColumnGeneration.py instances/example.sparse 20 gas results.csv 10
~~~

## Pricing backends

### `gurobi`

Solves each pricing problem with Gurobi. This is the exact classical pricing backend, subject to Gurobi finding an optimal solution.

### `dwave`

Calls `Dwave_pricing.dwave_optimize`. If the returned objective value is not greater than `1e-8`, the script retries that pricing problem with Gurobi.

### `gas`

Calls `Dwave_pricing.gas_optimize` to request up to `nb_sol` candidate solutions. It adds every candidate whose objective value is greater than `1e-8`. If no candidate is positive, it falls back to Gurobi.

The script reports the number of quantum and classical pricing calls. These counts reflect the calls tracked by the program, including fallback behavior; they are not measures of hardware execution time.

## Output

The program prints:

- Instance name and partitioning statistics.
- Column-generation progress, including the current objective and the number of closed subproblems.
- The final column-generation objective, iteration count, pricing-call counts, and runtime.
- Values from several additional relaxation routines in `MaxCut_Intersection`.

Results are appended to the CSV file specified by `csv_file` (or `results.csv`). The file contains columns for the instance, graph density, objective, iterations, runtime, partition statistics, and relaxation values. If an instance with the same filename is already present, the script updates that row: iteration, call-count, and runtime fields are averaged across executions, while other fields are replaced with the latest values.

## Configuration and notes

- Set `DEBUG = True` in `ColumnGeneration.py` to enable additional diagnostics and Gurobi output. The script may also write `master.lp` and draw graphs when debug drawing is enabled.
- Graph visualization uses Matplotlib. In a headless environment, the drawing helper saves a PNG file instead of opening a window.
- `size_max` is passed to the project’s KaHIP-based partitioning helper. The resulting partition and its edge coverage depend on that helper’s behavior.
- The program expects the imported project modules and their dependencies to be configured correctly before execution.
- The column-generation loop uses a reduced-cost threshold of `1e-8` to decide whether to add a column or close a subproblem.

