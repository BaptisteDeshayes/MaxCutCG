import gurobipy as gp
from gurobipy import GRB

# Create a new model
model = gp.Model("LP_Test")

# Create variables
x = model.addVar(name="x")
y = model.addVar(name="y")

# Set objective function: maximize 3x + 2y
model.setObjective(3*x + 2*y, GRB.MAXIMIZE)

# Add constraints
model.addConstr(x + y <= 4, "constraint1")
model.addConstr(2*x + y <= 7, "constraint2")
model.addConstr(x >= 0, "constraint3")
model.addConstr(y >= 0, "constraint4")

# Solve the model
model.optimize()

# Display results
if model.status == GRB.OPTIMAL:
    print(f"Optimal solution found!")
    print(f"x = {x.X}")
    print(f"y = {y.X}")
    print(f"Objective value = {model.ObjVal}")
else:
    print("Optimization did not find an optimal solution")
