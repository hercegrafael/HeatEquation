from math import log2
import matplotlib.pyplot as plt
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
        netze = [8, 16, 32, 64, 128, 256]
        fehler = []
        zeiten = []
        for n in netze:
            start = perf_counter()
            fehler.append(loese(n))
            zeiten.append(perf_counter() - start)
            print(f"n={n:4d}  Fehler={fehler[-1]:.2e}  Zeit={zeiten[-1]:.3f}s")

        for i in range(1, len(netze)):
            print(f"Ordnung {netze[i-1]} -> {netze[i]}: {log2(fehler[i-1] / fehler[i]):.2f}")

        # Vergleichslinie mit Ordnung 2, etwas nach unten verschoben, damit man beide sieht
        theorie = [0.5 * fehler[0] * (n / 8)**(-2) for n in netze]

        fig, (links, rechts) = plt.subplots(1, 2, figsize=(10, 4))

        links.loglog(netze, fehler, "o-", label="FEM-Lösung")
        links.loglog(netze, theorie, "--", color="gray", label="Steigung für Ordnung 2")
        links.set_ylabel("L2-Fehler")
        links.set_title("Genauigkeit")
        links.legend()

        rechts.loglog(netze, zeiten, "o-", color="tab:orange")
        rechts.set_ylabel("Rechenzeit [s]")
        rechts.set_title("Aufwand")

        for ax in (links, rechts):
            ax.set_xlabel("Netzauflösung n (n x n Kästchen)")
            ax.set_xticks(netze, netze)
            ax.minorticks_off()
            ax.grid(alpha=0.3)

        fig.tight_layout()
        fig.savefig("praesentation/netzkonvergenz.png", dpi=200)