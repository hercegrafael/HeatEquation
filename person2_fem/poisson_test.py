from firedrake import *

# 1. Netz: Einheitsquadrat, 16 x 16 Kästchen, jedes in 2 Dreiecke geteilt
mesh = UnitSquareMesh(16, 16)

# 2. Funktionenraum: stetig, linear auf jedem Dreieck
V = FunctionSpace(mesh, "CG", 1)

# 3. Unbekannte und Testfunktion
T = TrialFunction(V)
v = TestFunction(V)

# 4. Ausgedachte Lösung und das passende f
x, y = SpatialCoordinate(mesh)
T_exakt = sin(pi*x) * sin(pi*y)
f = 2*pi**2 * T_exakt

# 5. Schwache Form: a = linke Seite, L = rechte Seite
a = dot(grad(T), grad(v)) * dx
L = f * v * dx

# 6. Randbedingung T = 0 und lösen
rand = DirichletBC(V, 0, "on_boundary")
T_h = Function(V)
solve(a == L, T_h, bcs=rand)

# 7. Fehler
print("L2-Fehler:", errornorm(T_exakt, T_h))