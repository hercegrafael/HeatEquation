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

## Code von anderen verwenden

Zum Beispiel den gemeinsamen Solver, sobald `person2_fem/solver.py` existiert:

```python
from person2_fem.solver import solve_heat
```

Das Skript dann aus dem Hauptordner starten, mit Punkt statt Schrägstrich und ohne `.py`:

```bash
python -m person5_cpu_gpu.mein_skript
```

Vorschlag für die gemeinsame Schnittstelle (bitte zusammen festlegen):

```python
solve_heat(mesh, material, boundary_conditions, dt, theta)
```

## Software

Python, [Firedrake](https://www.firedrakeproject.org), Gmsh, ParaView, NumPy, Matplotlib
