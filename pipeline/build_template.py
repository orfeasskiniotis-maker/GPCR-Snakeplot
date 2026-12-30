"""Build a class template: generic number -> fixed (x, y) slot on the snake plot.

For a residue on helix h at position p (see the roadmap):

    theta = phi_h + 100 deg * d_h * (p - 50)        (angle around the helix)
    x     = X_h + R * sin(theta)                    (column + helix wiggle)
    z     = Z_h + 1.5 A * d_h * (p - 50)            (height in the membrane)

d_h is +1 when the helix runs from the inside of the cell to the outside
(TM2, 4, 6) and -1 when it runs inwards (TM1, 3, 5, 7). Because the helix
direction flips, its residues also turn the other way around the membrane
normal, which is why d_h appears in theta too (the roadmap formula leaves
this sign out).

theta = 0 means the residue faces the centre of the helix bundle (towards
the ligand pocket); theta = 180 faces the lipids. The page draws residues
with cos(theta) > 0 as "front" and the rest slightly faded.

Where Z_h and phi_h come from
-----------------------------
Two sources:

experimental (used when a class has enough structures)
    Every inactive-state structure of the class that GPCRdb lists and OPM
    has placed in a membrane (best resolution per receptor, any species).
    OPM puts the membrane normal on the z axis with z = 0 at the bilayer
    centre, so for each structure:
      Z_h   = height of the x50 C-alpha (positive = outside the cell)
      phi_h = angle of residues x40-x60 around their helix axis, relative
              to the bundle centre (circular mean)
    The template takes the mean Z_h and the circular mean phi_h over all
    structures, and OPM's mean membrane half-thickness. See experimental.py.

alphafold (fallback when a class has too few structures)
    One AlphaFold model, with the membrane estimated from the model itself:
      membrane normal = average direction of the seven TM helix axes
      membrane centre = average position of the seven x50 C-alpha atoms

    The centre of the x50 atoms is about 6 A off the real membrane centre. With --membrane, one
    OPM structure of the class (or a class with the same numbers) corrects that: the helices keep
    their places relative to each other, and are moved so that their mean height is the one in OPM.

Usage:
    python build_template.py adrb2_human A                 # experimental, falls back to AlphaFold
    python build_template.py t2r46_human T2 --alphafold    # AlphaFold only
    python build_template.py o51e2_human O1 --alphafold --membrane=8F76    # AlphaFold, membrane from OPM
    python build_template.py or1a1_human O2 --alphafold --membrane=8F76
    python build_template.py --redraw                      # after changing the drawing constants: new
                                                           # slots for every class, same measurements
"""
import json
import math
import sys
from pathlib import Path

import gemmi
import numpy as np

import sources
from generic_numbers import parse

OUT = Path(__file__).parent.parent / "site" / "data" / "templates"

# Drawing constants (SVG pixels). y = 0 is the membrane centre, up is outside.
BEAD = 12.0            # radius of a residue's circle; the same as BEAD in site/js/loops.js
TOUCH = 2 * BEAD + 1.2 # closest that two residues of a helix may be: the circles with their outline just touch
PX_PER_A = 16.8        # vertical scale: 1.5 A rise per residue -> 25.2 px, so that neighbours touch
RISE_A = 1.5           # alpha-helix rise per residue
TURN_DEG = 100.0       # alpha-helix turn per residue
HELIX_R = 20.0         # drawn helix radius
COLUMN = 82.0          # distance between helix columns
H8_MIN_STEP = 14.0     # helix 8: at least this far along the membrane per residue
MEMBRANE_HALF_A = 15.0 # half the hydrophobic thickness when there is no OPM value (~30 A)
MIN_STRUCTURES = 4     # fewer usable experimental structures than this -> AlphaFold


def ca_coords(cif_path):
    st = gemmi.read_structure(str(cif_path))
    chain = st[0][0]
    return {r.seqid.num: np.array(r["CA"][0].pos.tolist()) for r in chain}


def helix_axis(points):
    """Best-fit line through C-alpha atoms: centre point and unit direction."""
    centre = points.mean(axis=0)
    direction = np.linalg.svd(points - centre)[2][0]
    if np.dot(points[-1] - points[0], direction) < 0:  # point along the sequence
        direction = -direction
    return centre, direction


def tm_residues(residues, ca):
    """{helix: [(position, sequence_number), ...]} for TM residues that have a C-alpha."""
    tm = {}
    for r in residues:
        g = parse(r["display_generic_number"])
        if r["protein_segment"].startswith("TM") and g and r["sequence_number"] in ca:
            tm.setdefault(g.helix, []).append((g.position, r["sequence_number"]))
    return tm


def helix_params(tm, ca, normal, centre):
    """Measure Z_h and phi_h of each helix.

    normal: unit membrane normal pointing out of the cell; centre: a point on
    the membrane mid-plane. Returns {h: {"Z50_A", "phi", "dir"}} for every
    helix with at least 8 residues and its x50 present.
    """
    axes = {h: helix_axis(np.array([ca[s] for _, s in v])) for h, v in tm.items() if len(v) >= 8}
    bundle = np.mean([axes[h][0] for h in axes], axis=0)
    out = {}
    for h, v in sorted(tm.items()):
        x50 = next((s for p, s in v if p == 50), None)
        if h not in axes or x50 is None:
            continue
        c, u = axes[h]
        d = 1 if np.dot(u, normal) > 0 else -1

        def angle(pos):
            """Angle (deg) of a C-alpha around the helix axis, 0 = towards bundle centre."""
            a = pos - c; a -= np.dot(a, u) * u
            t = bundle - c; t -= np.dot(t, u) * u
            return np.degrees(np.arctan2(np.dot(np.cross(t, a), normal), np.dot(t, a)))

        # Remove the ideal 100 deg/residue turn, then average what is left.
        offsets = [np.radians(angle(ca[s]) - TURN_DEG * d * (p - 50))
                   for p, s in v if 40 <= p <= 60 and p == int(p)]
        out[h] = {
            "Z50_A": float(np.dot(ca[x50] - centre, normal)),
            "phi": float(np.degrees(np.arctan2(np.mean(np.sin(offsets)), np.mean(np.cos(offsets))))),
            "dir": d,
        }
    return out


def membrane_frame(residues, ca):
    """Estimate the membrane from an AlphaFold model.

    Returns (tm, axes, x50, normal, centre, bundle): the TM residues, each helix's centre and direction,
    its x50 C-alpha, the membrane normal pointing out of the cell, the membrane centre (the mean of the
    x50 C-alphas) and the bundle centre (the mean of the helix centres).
    """
    tm = tm_residues(residues, ca)
    axes = {h: helix_axis(np.array([ca[s] for _, s in v])) for h, v in tm.items()}
    # TM1 runs inwards, TM2 outwards, ... so flip every other axis and average.
    normal = sum((-1) ** h * axes[h][1] for h in axes)
    normal /= np.linalg.norm(normal)
    x50 = {h: ca[next(s for p, s in v if p == 50)] for h, v in tm.items()}
    return tm, axes, x50, normal, np.mean(list(x50.values()), axis=0), np.mean([c for c, _ in axes.values()], axis=0)


def alphafold_params(entry_name):
    """Helix parameters measured on one AlphaFold model (membrane estimated from the model)."""
    residues = sources.gpcrdb_residues(entry_name)
    accession = sources.gpcrdb_protein(entry_name)["accession"]
    model_path, _ = sources.alphafold_model(accession)
    ca = ca_coords(model_path)
    tm, _, _, normal, centre, _ = membrane_frame(residues, ca)
    return helix_params(tm, ca, normal, centre), f"AlphaFold model of {accession}"


def opm_height(pdb_code):
    """Mean height of the seven x50 C-alphas in one OPM structure, and its half membrane thickness."""
    import experimental
    structure = next(s for s in sources.gpcrdb_structures() if s["pdb_code"] == pdb_code)
    result, why = experimental.measure(structure)
    if result is None:
        raise ValueError(f"{pdb_code}: {why}")
    return float(np.mean([p["Z50_A"] for p in result["helices"].values()])), result["half"]


def bulge_place(helices, h, p, place):
    """Where to draw the extra residue of a bulge after position p, so that it covers no other residue.

    It has almost the same height and angle as residue p. So it goes to the nearest free spot
    beside the chain, as close as possible to the middle between p and p + 1.
    """
    a, b = place(h, p), place(h, p + 1)
    middle = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
    others = [place(h, q) for q in range(p - 4, p + 6)]
    spots = [(helices[h]["X"] + dx, middle[1] + dy) for dx in range(-32, 33) for dy in range(-30, 31)]
    free = [s for s in spots if all(math.dist(s, o) >= TOUCH for o in others)]
    return min(free, key=lambda s: math.dist(s, middle))


def helix8_steps(positions, theta):
    """Distance along the membrane of each helix 8 residue from the first one.

    Helix 8 lies on its side, and a helix seen from the side is wide enough that neighbours can
    partly sit above each other. Each residue goes as far left as it can without covering another.
    """
    placed = []
    for p in positions:
        y = HELIX_R * math.sin(math.radians(theta(p)))
        x = placed[-1][0] + H8_MIN_STEP if placed else 0.0
        for px, py in placed[-4:]:
            if abs(y - py) < TOUCH:
                x = max(x, px + math.sqrt(TOUCH ** 2 - (y - py) ** 2))
        placed.append((x, y))
    return dict(zip(positions, placed))


def make_slots(helices, membrane_half_a):
    def place(h, p):
        prm = helices[h]
        theta = math.radians(prm["phi"] + TURN_DEG * prm["dir"] * (p - 50))
        z = prm["Z50_A"] + RISE_A * prm["dir"] * (p - 50)
        return prm["X"] + HELIX_R * math.sin(theta), -z * PX_PER_A

    # Slots for every position x5-x95 (GPCRdb helices can run that far), plus a bulge slot after each one
    # (x55 -> bulge 551 at 55.1), so any receptor's bulges have a place.
    slots = {}
    for h, prm in helices.items():
        # (bulges only after two-digit positions: "x51" must stay position 51, not 5.1)
        for p in list(range(5, 96)) + [q + 0.1 for q in range(10, 95)]:
            theta = prm["phi"] + TURN_DEG * prm["dir"] * (p - 50)
            x, y = place(h, p) if p == int(p) else bulge_place(helices, h, int(p), place)
            key = f"{h}x{int(p)}" if p == int(p) else f"{h}x{int(p)}{round((p % 1) * 10)}"
            slots[key] = {
                "x": round(x, 1),
                "y": round(y, 1),
                "helix": h,
                "front": bool(np.cos(np.radians(theta)) > 0),
            }

    # Helix 8 lies flat along the inner membrane surface, to the right of TM7.
    h8_y = (membrane_half_a + 4) * PX_PER_A
    positions = range(40, 86)   # Class B1 helix 8 runs to about 8x72
    steps = helix8_steps(positions, lambda p: TURN_DEG * (p - 47))
    for p in positions:
        theta = TURN_DEG * (p - 47)
        x, y = steps[p]
        slots[f"8x{p}"] = {
            "x": round(helices[7]["X"] + 60 + x - steps[47][0], 1),
            "y": round(h8_y + y, 1),
            "helix": 8,
            "front": bool(np.cos(np.radians(theta)) > 0),
        }
    return slots


def build(entry_name, gpcr_class, force_alphafold=False, membrane=None):
    measured, half_a, structures = None, MEMBRANE_HALF_A, []
    if not force_alphafold:
        import experimental
        result = experimental.average_params(gpcr_class)
        if result["n"] >= MIN_STRUCTURES:
            measured, half_a, structures = result["helices"], result["half_thickness_A"], result["structures"]
            method = "experimental"
            source = (f"Mean over {result['n']} inactive-state experimental structures "
                      f"oriented in the membrane by OPM (best resolution per receptor)")
        else:
            print(f"only {result['n']} usable inactive structures for class {gpcr_class}: using AlphaFold")
    if measured is None:
        measured, source = alphafold_params(entry_name)
        method = "alphafold"
        source += "; too few inactive experimental structures for an average"
        if membrane:
            height, half_a = opm_height(membrane)
            shift = height - np.mean([m["Z50_A"] for m in measured.values()])
            for m in measured.values():
                m["Z50_A"] += shift
            source += f"; membrane from the OPM entry of {membrane}"

    helices = {}
    for h in range(1, 8):
        m = measured[h]
        helices[h] = {"X": (h - 1) * COLUMN, "Z50_A": round(m["Z50_A"], 2), "phi": round(m["phi"], 1),
                      "dir": m["dir"], **{k: m[k] for k in ("n", "Z50_sd", "phi_sd") if k in m}}

    template = {
        "class": gpcr_class,
        "reference": entry_name,
        "method": method,
        "source": source,
        "structures": structures,
        **({"membrane": membrane} if membrane else {}),
        "units": "SVG px; y = 0 is the membrane centre, negative y is outside the cell",
        "px_per_A": PX_PER_A,
        "membrane_half_A": round(half_a, 1),
        "membrane_half_px": round(half_a * PX_PER_A, 1),
        "helices": helices,
        "slots": make_slots(helices, half_a),
    }
    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / f"class{gpcr_class}.json"
    out.write_text(json.dumps(template, indent=1))
    print(f"wrote {out} ({method}, {len(template['slots'])} slots, membrane half-thickness {half_a:.1f} A)")
    for h, prm in helices.items():
        spread = f"   n {prm['n']}, sd {prm['Z50_sd']:.1f} A / {prm['phi_sd']:.0f} deg" if "n" in prm else ""
        print(f"  TM{h}: Z50 {prm['Z50_A']:+.1f} A, phase {prm['phi']:+.0f} deg, dir {prm['dir']:+d}{spread}")


def redraw():
    """Give every template new slots, from the measurements it already holds."""
    for path in sorted(OUT.glob("class*.json")):
        template = json.loads(path.read_text())
        helices = {int(h): prm for h, prm in template["helices"].items()}
        for h, prm in helices.items():
            prm["X"] = (h - 1) * COLUMN
        half_a = template["membrane_half_A"]
        template.update(px_per_A=PX_PER_A, membrane_half_px=round(half_a * PX_PER_A, 1), helices=helices,
                        slots=make_slots(helices, half_a))
        path.write_text(json.dumps(template, indent=1))
        print(f"redrew {path}")


if __name__ == "__main__":
    if "--redraw" in sys.argv:
        redraw()
        sys.exit()
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    build(args[0] if args else "adrb2_human", args[1] if len(args) > 1 else "A",
          force_alphafold="--alphafold" in sys.argv,
          membrane=next((a.split("=")[1] for a in sys.argv if a.startswith("--membrane=")), None))
