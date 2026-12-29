# Finite Element Simulation of CPU & GPU Cooling

How do numerical methods, geometry and cooling conditions influence heat dissipation in electronic devices?

## Wer arbeitet wo?

| Ordner | Thema | Name |
|---|---|---|
| `person1_grundlagen` | Grundlagen und Validierung | Matthias |
| `person2_fem` | FEM-Solver und Netzkonvergenz | Rafael |
| `person3_zeitintegration` | Zeitintegration | Manu |
| `person4_geometrien` | Kühlkörper-Geometrien | Andreas |
| `person5_cpu_gpu` | CPU-/GPU-Kühlung | Elias |
| `praesentation` | Folien und fertige Grafiken | alle |

**Jeder arbeitet nur in seinem eigenen Ordner.** So gibt es keine Konflikte, und am Schluss ist automatisch alles beisammen.

## Einmalig: Repo klonen

```bash
git clone https://github.com/hercegrafael/HeatEquation.git
cd HeatEquation
```

## Jedes Mal beim Arbeiten

Vor dem Arbeiten den neuesten Stand holen:

```bash
git pull
```

Nach dem Arbeiten speichern und hochladen (Ordner anpassen):

```bash
git add person1_grundlagen
git commit -m "Kurz beschreiben, was neu ist"
git pull --no-rebase --no-edit
git push
```

Wer lieber klickt, kann dafür [GitHub Desktop](https://desktop.github.com) verwenden.

## Solver verwenden

Der gemeinsame Solver liegt in [`person2_fem/solver.py`](person2_fem/solver.py). Er berechnet die **stationäre** Temperaturverteilung (Endzustand, keine Zeitabhängigkeit) in 2D.

```python
T = solve_steady(mesh, k, q, h, T_inf, chip, luft)
```

| Parameter | Bedeutung | Einheit | Beispiel |
|---|---|---|---|
| `mesh` | Firedrake-Netz, Längen in **Metern** | m | `RectangleMesh(...)` oder `Mesh("datei.msh")` |
| `k` | Wärmeleitfähigkeit | W/(m K) | `200.0` (Aluminium) |
| `q` | Wärmestromdichte vom Chip in den Kühlkörper | W/m² | `5000.0` |
| `h` | Wärmeübergangskoeffizient zur Luft | W/(m² K) | `100.0` |
| `T_inf` | Lufttemperatur | °C | `25.0` |
| `chip` | Nummer des Rands, an dem der Chip sitzt | | `3` |
| `luft` | Nummer(n) der Ränder zur Luft | | `4` oder `(1, 2, 4)` |

**Rückgabe:** eine Firedrake-`Function` mit der Temperatur in °C (stückweise linear, CG1).

Alle Ränder, die weder `chip` noch `luft` sind, sind automatisch isoliert. Mindestens ein Rand muss `luft` sein, sonst gibt es keine eindeutige Lösung.

### Beispiel

Aluminiumplatte, 4 cm breit und 1 cm dick, unten der Chip, oben Luft, Seiten isoliert. Zum Beispiel als `person4_geometrien/beispiel.py` speichern:

```python
from firedrake import *
from person2_fem.solver import solve_steady

# Ränder von RectangleMesh: 1 links, 2 rechts, 3 unten, 4 oben
mesh = RectangleMesh(40, 10, 0.04, 0.01)

k, q, h, T_inf = 200.0, 5000.0, 100.0, 25.0
T = solve_steady(mesh, k, q, h, T_inf, chip=3, luft=4)

T_max = T.dat.data_ro.max()
T_chip = assemble(T * ds(3)) / assemble(1 * ds(3, domain=mesh))   # Mittelwert am Chip
print("T max: ", T_max)      # 75.25
print("T Chip:", T_chip)     # 75.25
```

Aus dem **Hauptordner** starten, mit Punkt statt Schrägstrich und ohne `.py`:

```bash
python -m person4_geometrien.beispiel
```

Dafür muss die Python-Umgebung aktiv sein, in der [Firedrake](https://www.firedrakeproject.org/install.html) installiert ist.

Für ParaView einmalig `pip install vtk` ausführen, dann im Skript:

```python
VTKFile("ergebnis.pvd").write(T)
```

### Eigene Geometrie aus Gmsh

Chip-Rand und Luft-Rand brauchen je eine eigene Nummer (Physical Group), und auch die Fläche braucht eine. Beispiel für dieselbe Platte, diesmal auch an den Seiten von Luft gekühlt:

```python
import gmsh
from firedrake import *
from person2_fem.solver import solve_steady

CHIP, LUFT = 1, 2

gmsh.initialize()
gmsh.model.add("platte")
flaeche = gmsh.model.occ.addRectangle(0, 0, 0, 0.04, 0.01)
gmsh.model.occ.synchronize()
# Linien von addRectangle: 1 unten, 2 rechts, 3 oben, 4 links
gmsh.model.addPhysicalGroup(1, [1], CHIP)
gmsh.model.addPhysicalGroup(1, [2, 3, 4], LUFT)
gmsh.model.addPhysicalGroup(2, [flaeche], 1)
gmsh.option.setNumber("Mesh.MeshSizeMax", 0.001)
gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)   # nötig: neuere Formate liest Firedrake nicht
gmsh.model.mesh.generate(2)
gmsh.write("platte.msh")
gmsh.finalize()

mesh = Mesh("platte.msh")
T = solve_steady(mesh, 200.0, 5000.0, 100.0, 25.0, chip=CHIP, luft=LUFT)
print("T max:", T.dat.data_ro.max())      # ca. 58.6
```

### Umrechnungen

- **Chipleistung P in Watt:** `q = P / (chip_breite * b)`, wobei `b` die angenommene Tiefe des Kühlkörpers in Metern ist.
- **Thermischer Widerstand:** `R_th = (T_chip - T_inf) / P`
- **Kontrolle:** `assemble(q * ds(chip, domain=mesh))` (Wärme rein) muss gleich `assemble(h * (T - T_inf) * ds(luft))` (Wärme raus) sein, beides in W pro Meter Tiefe.

### Was der Solver rechnet

Gelöst wird −∇·(k∇T) = 0 mit k∇T·n = q am Chip und −k∇T·n = h(T − T∞) an der Luft. Schwache Form im Code:

```python
a = k*dot(grad(T), grad(v))*dx + h*T*v*ds(luft)
L = q*v*ds(chip) + h*T_inf*v*ds(luft)
```

Für die **Zeitintegration** bleiben `a` und `L` gleich, es kommt nur der Term ρ·c_p·∂T/∂t dazu.

**Grenzen:** `h` ist konstant, die Luftströmung wird nicht berechnet. Zeitabhängigkeit und Wärmequellen im Inneren (Q) sind nicht enthalten.

**Geprüft mit:** [`solver_test.py`](person2_fem/solver_test.py) (Vergleich mit Handrechnung und Energiebilanz) und [`mesh_convergence.py`](person2_fem/mesh_convergence.py) (der Fehler viertelt sich bei halber Gitterweite, [Diagramm](praesentation/netzkonvergenz.png)).

## Regeln für Menschen und KI-Assistenten

- Nur im eigenen Ordner Dateien anlegen oder ändern (siehe Tabelle oben), fertige Grafiken nach `praesentation`.
- Den gemeinsamen Solver importieren, nicht kopieren oder neu schreiben. Änderungen an `person2_fem/solver.py` vorher mit Rafael absprechen.
- Alles in SI-Einheiten rechnen (Meter, Watt, Kelvin), nur Temperaturen in °C angeben.
- Skripte immer aus dem Hauptordner mit `python -m ordner.skript` starten.
- Ergebnisse mit der Energiebilanz prüfen: Wärme rein = Wärme raus.

## Software

Python, [Firedrake](https://www.firedrakeproject.org), Gmsh, ParaView, NumPy, Matplotlib
