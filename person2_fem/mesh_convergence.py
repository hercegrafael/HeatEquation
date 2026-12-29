from math import log2
from time import perf_counter
from firedrake import *

def loese(n):
    """Löst das Testproblem auf einem n x n Netz und gibt den L2-Fehler zurück."""
    mesh = UnitSquareMesh(n, n)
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
    return errornorm(T_exakt, T_h)

loese(4)   # Aufwärmen: Firedrake kompiliert hier, das soll die Zeit nicht verfälschen

fehler_alt = None
for n in [8, 16, 32, 64, 128]:
    start = perf_counter()
    fehler = loese(n)
    zeit = perf_counter() - start

    if fehler_alt is None:
        print(f"n={n:4d}  Fehler={fehler:.2e}  Zeit={zeit:.3f}s")
    else:
        ordnung = (log2(fehler_alt / fehler))
        print(f"n={n:4d}  Fehler={fehler:.2e}  Zeit={zeit:.3f}s  Ordnung={ordnung:.2f}")
    fehler_alt = fehler