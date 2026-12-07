"""Portable 3D Physics, Conformer Minimization & Vina-Empirical Scoring Helper.

Zero-dependency core (works on bare Python 3.9+ and in GitHub Actions CI):
- PDB coordinate parser separating protein chains and bound heteroatom ligands
- Direct heavy-atom RMSD computation for pose redocking verification
- Trott & Olson (2010) Vina-parameterized 5-term empirical intermolecular scoring
  (gauss1, gauss2, steric repulsion, hydrophobic, H-bond + N_rot torsional penalty)
  plus per-residue contact decomposition for wild-type vs. mutant ddG ablation.

Optional RDKit / AutoDock Vina acceleration (run via `uv run --with rdkit`):
- ETKDGv3 3D conformer generation + MMFF94s force-field energy minimization
- 3D Radius of Gyration, NPR1/NPR2 shape descriptors, and max heavy-atom 3D span
- Wrapper for AutoDock Vina CLI / Python API when installed.
"""

from __future__ import annotations

import math
import shutil
import subprocess
from pathlib import Path
from typing import Any, Sequence

# AutoDock Vina atomic radii (Trott & Olson, J. Comput. Chem. 2010)
XS_RADII: dict[str, float] = {
    "C": 1.90,
    "N": 1.80,
    "O": 1.70,
    "S": 2.00,
    "P": 2.10,
    "F": 1.50,
    "CL": 1.80,
    "BR": 2.00,
    "I": 2.20,
    "H": 1.20,
}

# Trott & Olson (2010) Vina scoring weights
W_GAUSS1 = -0.035579
W_GAUSS2 = -0.005156
W_REPULSION = 0.840245
W_HYDROPHOBIC = -0.035069
W_HBOND = -0.587439
W_ROT = 0.05846


def parse_pdb_atoms(pdb_text: str, target_ligand_resn: str = "") -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Parse PDB text into (receptor_atoms, ligand_atoms), skipping hydrogens & waters."""
    receptor: list[dict[str, Any]] = []
    ligand: list[dict[str, Any]] = []
    target_u = target_ligand_resn.strip().upper()

    for line in pdb_text.splitlines():
        rec = line[:6].strip()
        if rec not in {"ATOM", "HETATM"} or len(line) < 54:
            continue
        resn = line[17:20].strip().upper()
        if resn in {"HOH", "WAT", "DOD"}:
            continue
        name = line[12:16].strip()
        el = (line[76:78].strip() if len(line) >= 78 else "").upper()
        if not el:
            el = "".join(c for c in name if c.isalpha())[:2].upper()
            if len(el) == 2 and el not in XS_RADII:
                el = el[0]
        if el == "H":
            continue
        try:
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError:
            continue
        atom = {
            "record": rec,
            "name": name,
            "resn": resn,
            "chain": line[21:22].strip() or "A",
            "resi": line[22:26].strip(),
            "element": el,
            "x": x,
            "y": y,
            "z": z,
        }
        if rec == "ATOM":
            receptor.append(atom)
        elif not target_u or resn == target_u:
            ligand.append(atom)
    return receptor, ligand


def compute_heavy_atom_rmsd(
    coords_a: Sequence[tuple[float, float, float]],
    coords_b: Sequence[tuple[float, float, float]],
) -> float:
    """Compute direct heavy-atom RMSD (Angstroms) between two equal-length coordinate sets."""
    if len(coords_a) != len(coords_b) or not coords_a:
        raise ValueError("Coordinate sets must be non-empty and equal length")
    sq_sum = 0.0
    for (x1, y1, z1), (x2, y2, z2) in zip(coords_a, coords_b):
        sq_sum += (x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2
    return round(math.sqrt(sq_sum / len(coords_a)), 4)


def score_complex_vina_empirical(
    receptor_atoms: Sequence[dict[str, Any]],
    ligand_atoms: Sequence[dict[str, Any]],
    n_rotatable: int = 5,
    cutoff_a: float = 8.0,
) -> dict[str, Any]:
    """Evaluate Vina 5-term empirical contact score (kcal/mol) + per-residue contributions.

    Explicitly labeled 'vina_empirical_static_score' (not a conformational search)
    so studies distinguish static crystal-pose scoring / residue-ablation ddG from
    full AutoDock Vina docking runs.
    """
    cutoff2 = cutoff_a * cutoff_a
    e_g1 = 0.0
    e_g2 = 0.0
    e_rep = 0.0
    e_hyd = 0.0
    e_hb = 0.0
    per_res: dict[str, float] = {}
    contacts = 0

    for la in ligand_atoms:
        lx, ly, lz = la["x"], la["y"], la["z"]
        lel = la["element"].upper()
        lr = XS_RADII.get(lel, 1.90)
        l_polar = lel in {"N", "O"}
        l_hydro = lel in {"C", "S", "CL", "BR", "I"}

        for ra in receptor_atoms:
            dx = lx - ra["x"]
            if abs(dx) > cutoff_a:
                continue
            dy = ly - ra["y"]
            if abs(dy) > cutoff_a:
                continue
            dz = lz - ra["z"]
            if abs(dz) > cutoff_a:
                continue
            d2 = dx * dx + dy * dy + dz * dz
            if d2 > cutoff2 or d2 < 1e-6:
                continue
            contacts += 1
            dist = math.sqrt(d2)
            rel = ra["element"].upper()
            rr = XS_RADII.get(rel, 1.90)
            d_surf = dist - (lr + rr)

            g1 = math.exp(-((d_surf / 0.5) ** 2))
            g2 = math.exp(-(((d_surf - 3.0) / 2.0) ** 2))
            rep = (d_surf * d_surf) if d_surf < 0.0 else 0.0

            hyd = 0.0
            if l_hydro and rel in {"C", "S"}:
                if d_surf <= 0.5:
                    hyd = 1.0
                elif d_surf < 1.5:
                    hyd = 1.5 - d_surf

            hb = 0.0
            if l_polar and rel in {"N", "O"}:
                if d_surf <= -0.7:
                    hb = 1.0
                elif d_surf < 0.0:
                    hb = -d_surf / 0.7

            pair_raw = W_GAUSS1 * g1 + W_GAUSS2 * g2 + W_REPULSION * rep + W_HYDROPHOBIC * hyd + W_HBOND * hb
            e_g1 += W_GAUSS1 * g1
            e_g2 += W_GAUSS2 * g2
            e_rep += W_REPULSION * rep
            e_hyd += W_HYDROPHOBIC * hyd
            e_hb += W_HBOND * hb

            res_key = f"{ra.get('chain','A')}:{ra.get('resn','UNK')}{ra.get('resi','')}"
            per_res[res_key] = per_res.get(res_key, 0.0) + pair_raw

    raw_total = e_g1 + e_g2 + e_rep + e_hyd + e_hb
    denom = 1.0 + W_ROT * max(0, int(n_rotatable))
    delta_g = raw_total / denom

    top_residues = sorted(
        [{"residue": k, "delta_g_contrib_kcal_mol": round(v / denom, 4)} for k, v in per_res.items()],
        key=lambda x: x["delta_g_contrib_kcal_mol"],
    )[:12]

    return {
        "method": "vina_empirical_static_score",
        "delta_g_kcal_mol": round(delta_g, 4),
        "raw_intermolecular_kcal_mol": round(raw_total, 4),
        "torsional_divisor": round(denom, 4),
        "n_rotatable": int(n_rotatable),
        "atom_contacts_within_cutoff": contacts,
        "components_kcal_mol": {
            "gauss1": round(e_g1, 4),
            "gauss2": round(e_g2, 4),
            "repulsion": round(e_rep, 4),
            "hydrophobic": round(e_hyd, 4),
            "hbond": round(e_hb, 4),
        },
        "top_stabilizing_residues": top_residues,
    }


def generate_3d_conformers_rdkit(smiles: str, n_confs: int = 8, seed: int = 42) -> dict[str, Any]:
    """Generate ETKDGv3 3D conformers & MMFF94s minimize via RDKit (requires rdkit installed)."""
    from rdkit import Chem  # type: ignore
    from rdkit.Chem import AllChem, Descriptors3D  # type: ignore

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=n_confs, params=params))
    if not cids:
        raise RuntimeError("ETKDGv3 embedding failed")

    res_opt = AllChem.MMFFOptimizeMoleculeConfs(mol_h, maxIters=500, mmffVariant="MMFF94s")
    energies = [(cid, float(e)) for cid, (conv, e) in zip(cids, res_opt) if conv != -1]
    if not energies:
        energies = [(cids[0], 0.0)]
    energies.sort(key=lambda x: x[1])
    best_cid, best_e = energies[0]

    rg = float(Descriptors3D.RadiusOfGyration(mol_h, confId=best_cid))
    npr1 = float(Descriptors3D.NPR1(mol_h, confId=best_cid))
    npr2 = float(Descriptors3D.NPR2(mol_h, confId=best_cid))

    conf = mol_h.GetConformer(best_cid)
    heavy_pts = [
        (conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z)
        for i in range(mol_h.GetNumAtoms())
        if mol_h.GetAtomWithIdx(i).GetAtomicNum() > 1
    ]
    max_span = 0.0
    for i in range(len(heavy_pts)):
        x1, y1, z1 = heavy_pts[i]
        for j in range(i + 1, len(heavy_pts)):
            x2, y2, z2 = heavy_pts[j]
            d = math.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2)
            if d > max_span:
                max_span = d

    return {
        "method": "rdkit_etkdgv3_mmff94s",
        "smiles": smiles,
        "conformers_generated": len(cids),
        "best_energy_kcal_mol": round(best_e, 3),
        "radius_of_gyration_A": round(rg, 3),
        "npr1": round(npr1, 4),
        "npr2": round(npr2, 4),
        "max_heavy_atom_span_A": round(max_span, 3),
        "pdb_block": Chem.MolToPDBBlock(mol_h, confId=best_cid),
    }


def run_autodock_vina(
    receptor_pdbqt: Path,
    ligand_pdbqt: Path,
    center: tuple[float, float, float],
    box_size: tuple[float, float, float] = (22.0, 22.0, 22.0),
    exhaustiveness: int = 8,
    out_pdbqt: Path | None = None,
) -> dict[str, Any]:
    """Run local AutoDock Vina binary if installed on PATH."""
    vina_bin = shutil.which("vina")
    if not vina_bin:
        return {"available": False, "error": "AutoDock Vina CLI ('vina') not installed on PATH; use score_complex_vina_empirical or `uv run --with vina`."}
    cmd = [
        vina_bin,
        "--receptor", str(receptor_pdbqt),
        "--ligand", str(ligand_pdbqt),
        "--center_x", str(center[0]),
        "--center_y", str(center[1]),
        "--center_z", str(center[2]),
        "--size_x", str(box_size[0]),
        "--size_y", str(box_size[1]),
        "--size_z", str(box_size[2]),
        "--exhaustiveness", str(exhaustiveness),
    ]
    if out_pdbqt:
        cmd.extend(["--out", str(out_pdbqt)])
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=300, check=False)
    return {
        "available": True,
        "method": "autodock_vina_cli",
        "returncode": proc.returncode,
        "stdout": proc.stdout[-2000:],
        "stderr": proc.stderr[-1000:],
        "out_pdbqt": str(out_pdbqt) if out_pdbqt else "",
    }
