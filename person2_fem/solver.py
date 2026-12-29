from firedrake import *


def solve_steady(mesh, k, q, h, T_inf, chip, luft):
    """Stationäre Temperatur eines Kühlkörpers.

    k      Wärmeleitfähigkeit [W/(m K)]
    q      Wärmestromdichte vom Chip [W/m^2]
    h      Wärmeübergangskoeffizient zur Luft [W/(m^2 K)]
    T_inf  Lufttemperatur [°C]
    chip   Nummer des Chip-Rands im Netz
    luft   Nummer(n) der Ränder zur Luft, z. B. 4 oder (1, 2, 4)
    Alle übrigen Ränder sind isoliert.
    """
    V = FunctionSpace(mesh, "CG", 1)
    T = TrialFunction(V)
    v = TestFunction(V)

    a = k*dot(grad(T), grad(v)) * dx + h*T*v*ds(luft)
    L = q*v * ds(chip) + h * T_inf * v * ds(luft)

    T_h = Function(V, name="Temperatur")
    solve(a == L, T_h)
    return T_h