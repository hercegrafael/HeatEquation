from firedrake import *
from solver import solve_steady

breite, dicke = 0.04, 0.01                      # 4 cm x 1 cm
k, q, h, T_inf = 200.0, 5000.0, 100.0, 25.0

mesh = RectangleMesh(40, 10, breite, dicke)     # Ränder: 1 links, 2 rechts, 3 unten, 4 oben
T_h = solve_steady(mesh, k, q, h, T_inf, chip=3, luft=4)

print("T max:", T_h.dat.data.max())
print("T min:", T_h.dat.data.min())
print("Wärme rein:", assemble(q * ds(3, domain=mesh)))
print("Wärme raus:", assemble(h * (T_h - T_inf) * ds(4)))