import csv
import math
from pathlib import Path

import main as mef_main


def parse_inp(path: Path):
    with path.open("r", encoding="utf-8") as f:
        title = f.readline().strip()
        f.readline()  # Type-element
        type_el = int(f.readline().strip())
        f.readline()  # Parametre_pb
        nb_nodes, nb_elements, num_material, nb_physics = map(int, f.readline().split())
        f.readline()  # Noeuds
        nodes = {}
        for _ in range(nb_nodes):
            line = f.readline().split()
            n = int(line[0])
            x = float(line[1])
            y = float(line[2])
            nodes[n] = (x, y)
        f.readline()  # Elements
        elements = []
        for _ in range(nb_elements):
            line = f.readline().split()
            # id, n1, n2, mat
            _, n1, n2, km = map(int, line)
            elements.append((n1, n2, km))
        f.readline()  # Proprietes
        # Read first material line only
        line = f.readline().split()
        # Material: E, b, h
        mat_id = int(line[0])
        E = float(line[1])
        b = float(line[2])
        h = float(line[3])
        f.readline()  # CL
        # Skip BCs until -9999
        while True:
            line = f.readline().split()
            if not line:
                break
            if line[0] == "-9999":
                break
        f.readline()  # Sollicitations
        loads = []
        while True:
            line = f.readline().split()
            if not line:
                break
            if line[0] == "-9999":
                break
            n = int(line[0])
            fx = float(line[1])
            fy = float(line[2])
            mz = float(line[3])
            loads.append((n, fx, fy, mz))

    return {
        "type": type_el,
        "nodes": nodes,
        "elements": elements,
        "E": E,
        "b": b,
        "h": h,
        "loads": loads,
        "title": title,
    }


def read_displacements(csv_path: Path):
    disp = {}
    with csv_path.open("r", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter=';')
        header = next(reader)
        for row in reader:
            if not row:
                continue
            n = int(row[0])
            # Expect three dofs for beam: ux, uy, theta
            vals = [float(x) for x in row[1:]]
            disp[n] = vals
    return disp


def read_stresses(csv_path: Path):
    data = []
    with csv_path.open("r", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter=';')
        header = next(reader)
        for row in reader:
            if not row:
                continue
            # Some files may have blank separators lines; guard against them
            try:
                el = int(row[0])
                n = int(row[1])
            except ValueError:
                continue
            # For beam: N, T, M follow
            vals = [float(x) for x in row[2:5]]
            data.append({"element": el, "node": n, "N": vals[0], "T": vals[1], "M": vals[2]})
    return data


def run_and_check():
    inp = Path("poutre_flexion.inp")
    cfg = parse_inp(inp)
    assert cfg["type"] == 3, "Le test nécessite type == 3 (poutre)."

    # Beam geometry and properties
    xs = [p[0] for p in cfg["nodes"].values()]
    ys = [p[1] for p in cfg["nodes"].values()]
    y_span = max(ys) - min(ys)
    if y_span > 1e-9:
        print("Avertissement: la poutre n'est pas alignée sur x, le test suppose y constant.")
    x_min = min(xs)
    x_max = max(xs)
    # Identify nodes at ends by x
    n_fixed = min(cfg["nodes"], key=lambda k: cfg["nodes"][k][0])
    n_free = max(cfg["nodes"], key=lambda k: cfg["nodes"][k][0])
    L = x_max - x_min

    E = cfg["E"]
    b, h = cfg["b"], cfg["h"]
    A = b * h
    I = b * h**3 / 12.0

    # Load: take vertical load at free end if present, otherwise magnitude of first Fy
    P = None
    for (n, fx, fy, mz) in cfg["loads"]:
        if n == n_free and abs(fy) > 0:
            P = abs(fy)
            break
    if P is None and cfg["loads"]:
        P = abs(cfg["loads"][0][2])
    assert P is not None, "Aucune charge verticale trouvée pour le test."

    # Closed-form solutions for cantilever with tip load P
    v_tip_ref = P * L**3 / (3.0 * E * I)
    th_tip_ref = P * L**2 / (2.0 * E * I)
    V_fixed_ref = P
    M_fixed_ref = P * L

    # Run the solver
    mef_main.main()

    # Read outputs
    title = cfg["title"]
    disp_path = Path(f"deplacements_{title}.csv")
    stress_path = Path(f"stress_{title}.csv")
    disp = read_displacements(disp_path)
    stresses = read_stresses(stress_path)

    # Extract tip DOFs (assuming [ux, uy, theta])
    ux_tip, uy_tip, th_tip = disp[n_free]

    # Extract internal forces at the fixed end (pick first matching row)
    fixed_rows = [r for r in stresses if r["node"] == n_fixed]
    if not fixed_rows:
        # Fallback: pick the row with minimal node x-coordinate
        x_by_node = {n: cfg["nodes"][n][0] for n in cfg["nodes"]}
        min_x = min(x_by_node.values())
        fixed_rows = [r for r in stresses if abs(x_by_node.get(r["node"], 1e99) - min_x) < 1e-9]

    # Use first row found for comparison
    N_fixed = fixed_rows[0]["N"]
    T_fixed = fixed_rows[0]["T"]
    M_fixed = fixed_rows[0]["M"]

    # Compute errors (magnitudes; sign conventions may vary)
    def rel_err(num, ref):
        denom = max(abs(ref), 1e-12)
        return abs(abs(num) - abs(ref)) / denom

    ev = rel_err(uy_tip, v_tip_ref)
    et = rel_err(th_tip, th_tip_ref)
    eV = rel_err(T_fixed, V_fixed_ref)
    eM = rel_err(M_fixed, M_fixed_ref)

    print("Test numérique poutre (cantilever, charge en bout)")
    print(f"- L = {L:.6g}, E = {E:.6g}, b = {b:.6g}, h = {h:.6g}, I = {I:.6g}")
    print(f"- P = {P:.6g}")
    print(f"- Déplacement tip (uy): num = {uy_tip:.6g}, ref = {v_tip_ref:.6g}, rel.err = {ev:.3%}")
    print(f"- Rotation tip (theta): num = {th_tip:.6g}, ref = {th_tip_ref:.6g}, rel.err = {et:.3%}")
    print(f"- Effort tranchant à l'encastrement: num = {T_fixed:.6g}, ref = {V_fixed_ref:.6g}, rel.err = {eV:.3%}")
    print(f"- Moment à l'encastrement: num = {M_fixed:.6g}, ref = {M_fixed_ref:.6g}, rel.err = {eM:.3%}")

    # Simple pass/fail with modest tolerances
    ok = (ev < 0.05) and (et < 0.05) and (eV < 0.05) and (eM < 0.05)
    print(f"=> Test {'OK' if ok else 'ECHEC'} (tolérance 5%)")


if __name__ == "__main__":
    run_and_check()

