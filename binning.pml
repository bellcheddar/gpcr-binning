python

import os
import csv
import datetime
from pymol import cmd

# ============================================================
# Configuration
# ============================================================

REFERENCE_PDB = "7RG9"

TARGET_PDBS = [
    "5VAI","6B3J","6ORV","6VCB","6X18","6X19","6X1A","6XOX",
    "7C2E","7DUQ","7DUR","7E14","7EVM","7FIM","7KI0","7KI1",
    "7LCI","7LCJ","7LCK","7LLL","7LLY","7RGP","7RTB","7S1M",
    "7S3I","7VBH","7VBI","7X8R","7X8S","8JIP","8JIR","8JIS",
    "8YW3","8YWF","9BYO","9C0K","9EBN","9IVG","9IVM","9J1P",
    "5VEW","5VEX","6KJV","6KK1","6KK7","6LN2"
]

PDB_DIR   = "PDB"
CSV_INPUT = "binning_input.csv"
INPUT_DIR = "boltz_cif"

_timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
OUTPUT_CSV = f"binning_analysis_{_timestamp}.csv"
LOG_FILE   = f"binning_analysis_{_timestamp}.log"

# ============================================================
# Logger
# ============================================================

def log(msg):
    with open(LOG_FILE, "a") as lf:
        lf.write(msg + "\n")
    print(msg)

# ============================================================
# Category + ligand + pIC + Probability + Confidence map
# ============================================================

def load_category_map(csv_path):
    """
    Parse binning_input.csv with columns:

    PDB_ID,Category,Ligand_type,pIC,Probability,Confidence

    and handle potential UTF-8 BOM on the first header.
    """
    cat_map = {}
    lig_map = {}

    if not os.path.isfile(csv_path):
        log(f"WARNING: CSV file not found: {csv_path}; Category will be 'Unknown'")
        return cat_map, lig_map

    with open(csv_path, newline="", encoding="utf-8-sig") as f:
        # Read raw header line to strip BOM and normalize names
        first_line = f.readline()
        if not first_line:
            log(f"WARNING: CSV file {csv_path} is empty")
            return cat_map, lig_map

        raw_headers = first_line.strip().split(",")
        headers = [h.lstrip("\ufeff").strip() for h in raw_headers]

        # Map index -> logical column name
        colmap = {}
        for idx, name in enumerate(headers):
            lname = name.lower()
            if lname == "pdb_id":
                colmap["PDB_ID"] = idx
            elif lname == "category":
                colmap["Category"] = idx
            elif lname == "ligand_type":
                colmap["Ligand_type"] = idx
            elif lname == "pic":
                colmap["pIC"] = idx
            elif lname == "probability":
                colmap["Probability"] = idx
            elif lname == "confidence":
                colmap["Confidence"] = idx

        reader = csv.reader(f)
        for row in reader:
            if not row:
                continue

            def get_col(key):
                idx = colmap.get(key, None)
                if idx is None or idx >= len(row):
                    return ""
                return row[idx].strip()

            pdb_id       = get_col("PDB_ID")
            pdb_id_upper = pdb_id.upper()
            category     = get_col("Category")
            ligand_type  = get_col("Ligand_type")
            pic          = get_col("pIC")
            prob         = get_col("Probability")
            conf         = get_col("Confidence")

            if pdb_id_upper:
                cat_map[pdb_id_upper] = category if category else "Unknown"
                lig_map[pdb_id_upper] = {
                    "Ligand_type": ligand_type if ligand_type else "Unknown",
                    "pIC":         pic if pic else "",
                    "Probability": prob if prob else "",
                    "Confidence":  conf if conf else "",
                }

    log(f"Loaded category/ligand annotations for {len(cat_map)} PDB IDs from {csv_path}")
    return cat_map, lig_map

# ============================================================
# GLP-1R chain identification
# ============================================================

def find_glp1r_chain(pdb_id):
    """
    Priority:
      1) GLR
      2) R
      3) chain with ARG380 and LYS346
      4) chain with either ARG380 or LYS346
      5) A/B/C if large and not G-like
      6) first non-G-like, else first
    """
    chains = cmd.get_chains(pdb_id)
    if not chains:
        return None

    if "GLR" in chains:
        return "GLR"
    if "R" in chains:
        return "R"

    for ch in chains:
        sel_arg380 = f"{pdb_id} and chain {ch} and resi 380 and resn ARG and name CA"
        sel_lys346 = f"{pdb_id} and chain {ch} and resi 346 and resn LYS and name CA"
        if cmd.count_atoms(sel_arg380) > 0 and cmd.count_atoms(sel_lys346) > 0:
            return ch

    for ch in chains:
        sel_arg380 = f"{pdb_id} and chain {ch} and resi 380 and resn ARG and name CA"
        sel_lys346 = f"{pdb_id} and chain {ch} and resi 346 and resn LYS and name CA"
        if cmd.count_atoms(sel_arg380) > 0 or cmd.count_atoms(sel_lys346) > 0:
            return ch

    def is_gprotein_like(name):
        if not name:
            return False
        u = str(name).upper()
        if u.startswith("G"):
            return True
        if u in ["N", "S"]:
            return True
        return False

    for candidate in ["A", "B", "C"]:
        if candidate in chains and not is_gprotein_like(candidate):
            n_ca = cmd.count_atoms(f"{pdb_id} and chain {candidate} and name CA")
            if n_ca > 100:
                return candidate

    for ch in chains:
        if not is_gprotein_like(ch):
            return ch
    return chains[0]

# ============================================================
# Distance helper
# ============================================================

def measure_ca_distance(pdb1, chain1, pdb2, chain2, resn, resi1, resi2=None):
    if resi2 is None:
        resi2 = resi1
    sel1 = f"{pdb1} and chain {chain1} and resi {resi1} and resn {resn} and name CA"
    sel2 = f"{pdb2} and chain {chain2} and resi {resi2} and resn {resn} and name CA"
    if cmd.count_atoms(sel1) == 0 or cmd.count_atoms(sel2) == 0:
        return None
    return round(cmd.get_distance(sel1, sel2), 3)

# ============================================================
# Motif utilities
# ============================================================

_motif_buffer = []

def _collect_motif_residues(resi, resn):
    global _motif_buffer
    try:
        r = int(resi)
    except ValueError:
        return
    _motif_buffer.append((r, resn))

def build_residue_list(obj_name, chain, window_start, window_end):
    global _motif_buffer
    _motif_buffer = []
    sel = (
        f"{obj_name} and chain {chain} and polymer.protein "
        f"and name CA and resi {window_start}-{window_end}"
    )
    cmd.iterate(sel, "_collect_motif_residues(resi, resn)", space=globals())
    if not _motif_buffer:
        return []

    aa3_to_1 = {
        "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C",
        "GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I",
        "LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P",
        "SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V",
    }

    res_list = []
    for r, resn in sorted(set(_motif_buffer), key=lambda x: x[0]):
        one = aa3_to_1.get(resn.upper(), "X")
        res_list.append((r, one))
    return res_list

def find_motif_resi(obj_name, chain, window_start, window_end, motif, target_letter):
    res_list = build_residue_list(obj_name, chain, window_start, window_end)
    if not res_list:
        return None
    seq_str = "".join(a for _, a in res_list)
    mlen = len(motif)
    for i in range(0, len(seq_str) - mlen + 1):
        if seq_str[i:i+mlen] == motif:
            try:
                offset = motif.index(target_letter)
            except ValueError:
                return None
            return res_list[i + offset][0]
    return None

# ============================================================
# ARG: GTLRFI motif
# ============================================================

def measure_arg_with_offset(tgt_pdb, tgt_chain, ref_pdb, ref_chain):
    dist = measure_ca_distance(tgt_pdb, tgt_chain, ref_pdb, ref_chain, "ARG", 380)
    if dist is not None:
        return dist

    motif = "GTLRFI"
    window_start, window_end = 300, 420
    ref_resi = find_motif_resi(ref_pdb, ref_chain, window_start, window_end, motif, "R")
    tgt_resi = find_motif_resi(tgt_pdb, tgt_chain, window_start, window_end, motif, "R")
    if ref_resi is None or tgt_resi is None:
        return None

    model = cmd.get_model(
        f"{tgt_pdb} and chain {tgt_chain} and resi {tgt_resi} and name CA"
    )
    if not model.atom or model.atom[0].resn.upper() != "ARG":
        return None

    return measure_ca_distance(
        tgt_pdb, tgt_chain, ref_pdb, ref_chain, "ARG", tgt_resi, ref_resi
    )

# ============================================================
# LYS: TDIKCR / TDIAFR motifs
# ============================================================

def measure_lys_with_offset(tgt_pdb, tgt_chain, ref_pdb, ref_chain):
    dist_lys = measure_ca_distance(tgt_pdb, tgt_chain, ref_pdb, ref_chain, "LYS", 346)
    if dist_lys is not None:
        return dist_lys, "LYS"

    window_start, window_end = 300, 420
    ref_resi = find_motif_resi(
        ref_pdb, ref_chain, window_start, window_end, "TDIKCR", "K"
    )
    if ref_resi is None:
        return None, "N/A"

    tgt_resi = find_motif_resi(
        tgt_pdb, tgt_chain, window_start, window_end, "TDIKCR", "K"
    )
    if tgt_resi is None:
        tgt_resi = find_motif_resi(
            tgt_pdb, tgt_chain, window_start, window_end, "TDIAFR", "A"
        )
    if tgt_resi is None:
        return None, "N/A"

    model = cmd.get_model(
        f"{tgt_pdb} and chain {tgt_chain} and resi {tgt_resi} and name CA"
    )
    if not model.atom:
        return None, "N/A"
    target_resn = model.atom[0].resn.upper()

    if target_resn == "LYS":
        dist_lys = measure_ca_distance(
            tgt_pdb, tgt_chain, ref_pdb, ref_chain, "LYS", tgt_resi, ref_resi
        )
        return dist_lys, "LYS"

    if target_resn == "ALA":
        sel1 = (
            f"{tgt_pdb} and chain {tgt_chain} and "
            f"resi {tgt_resi} and resn ALA and name CA"
        )
        sel2 = (
            f"{ref_pdb} and chain {ref_chain} and "
            f"resi {ref_resi} and resn LYS and name CA"
        )
        if cmd.count_atoms(sel1) > 0 and cmd.count_atoms(sel2) > 0:
            dist = round(cmd.get_distance(sel1, sel2), 3)
        else:
            dist = None
        return dist, "ALA"

    return None, target_resn

# ============================================================
# Table printer (now includes Confidence)
# ============================================================

def print_results_table(results):
    fieldnames = [
        "PDB","Chain","RMSD","ARG380","LYS346",
        "Residue","Type","Ligand","pIC","Probability","Confidence",
    ]

    widths = {f: len(f) for f in fieldnames}
    for row in results:
        mapped_row = {
            "PDB":         row.get("PDB", ""),
            "Chain":       row.get("GLP1R_chain", ""),
            "RMSD":        row.get("RMSD_superposition", ""),
            "ARG380":      row.get("ARG380_distance", ""),
            "LYS346":      row.get("LYS346_distance", ""),
            "Residue":     row.get("LYS346_target_residue", ""),
            "Type":        row.get("Agonist/Antagonist/Apo", ""),
            "Ligand":      row.get("Ligand_type", ""),
            "pIC":         row.get("pIC", ""),
            "Probability": row.get("Probability", ""),
            "Confidence":  row.get("Confidence", ""),
        }
        for f in fieldnames:
            widths[f] = max(widths[f], len(str(mapped_row.get(f, ""))))

    header_fmt = " ".join("{:" + str(widths[f]) + "}" for f in fieldnames)
    row_fmt = header_fmt

    log("")
    log("RESULT TABLE:")
    log(header_fmt.format(*fieldnames))
    log("-" * (sum(widths.values()) + 2 * (len(fieldnames) - 1)))

    for row in results:
        values = [
            row.get("PDB", ""),
            row.get("GLP1R_chain", ""),
            row.get("RMSD_superposition", ""),
            row.get("ARG380_distance", ""),
            row.get("LYS346_distance", ""),
            row.get("LYS346_target_residue", ""),
            row.get("Agonist/Antagonist/Apo", ""),
            row.get("Ligand_type", ""),
            row.get("pIC", ""),
            row.get("Probability", ""),
            row.get("Confidence", ""),
        ]
        log(row_fmt.format(*values))
    log("")

# ============================================================
# Local CIF loading
# ============================================================

def _shorten_dcv_name(fname):
    base = os.path.splitext(fname)[0]
    lower = base.lower()
    if "_model_" in lower:
        idx = lower.rfind("_model_")
        short_base = base[:idx]
        return short_base
    return base

def load_local_cifs():
    loaded = []
    if not os.path.isdir(INPUT_DIR):
        log(f"Input directory '{INPUT_DIR}' not found; proceeding without local CIFs.")
        return loaded

    cif_files = [f for f in os.listdir(INPUT_DIR) if f.lower().endswith(".cif")]
    if not cif_files:
        log(f"No .cif files found in '{INPUT_DIR}'; proceeding without local CIFs.")
        return loaded

    for fname in cif_files:
        path = os.path.join(INPUT_DIR, fname)
        short_id = _shorten_dcv_name(fname)
        obj_name = short_id
        try:
            cmd.load(path, obj_name)
            log(f"Loaded CIF: {fname} as object '{obj_name}' (short ID '{short_id}')")
            loaded.append((obj_name, short_id.upper()))
        except Exception as e:
            log(f"WARNING: Failed to load CIF '{fname}': {e}")
    return loaded

# ============================================================
# Main analysis
# ============================================================

def run_analysis():
    log("=" * 60)
    log("Starting GLP-1R analysis")
    log(f"Timestamp: {_timestamp}")
    log(f"Output CSV: {OUTPUT_CSV}")
    log(f"Log file: {LOG_FILE}")
    log("=" * 60)

    if not os.path.isdir(PDB_DIR):
        os.makedirs(PDB_DIR, exist_ok=True)
        log(f"Created PDB directory: {PDB_DIR}")

    category_map, ligand_map = load_category_map(CSV_INPUT)

    results = []

    ref_pdb = "REF_7RG9"
    log(f"Fetching reference structure: {REFERENCE_PDB}")
    try:
        cmd.fetch(REFERENCE_PDB, ref_pdb, async_=0, path=PDB_DIR)
    except Exception as e:
        log(f"ERROR: Could not fetch reference PDB {REFERENCE_PDB}: {e}")
        return

    ref_chain = find_glp1r_chain(ref_pdb)
    if ref_chain is None:
        log("ERROR: Could not identify GLP-1R chain in reference. Aborting.")
        return
    log(f"Reference GLP-1R chain: {ref_chain}")

    cmd.select("ref_receptor", f"{ref_pdb} and chain {ref_chain} and polymer.protein")

    ref_pdb_upper = REFERENCE_PDB.upper()
    ref_lig = ligand_map.get(ref_pdb_upper, {})

    results.append({
        "PDB":                    ref_pdb_upper,
        "GLP1R_chain":            ref_chain,
        "RMSD_superposition":     0.0,
        "ARG380_distance":        0.0,
        "LYS346_distance":        0.0,
        "LYS346_target_residue":  "LYS",
        "Agonist/Antagonist/Apo": category_map.get(ref_pdb_upper, "Unknown"),
        "Ligand_type":            ref_lig.get("Ligand_type", "Unknown"),
        "pIC":                    ref_lig.get("pIC", ""),
        "Probability":            ref_lig.get("Probability", ""),
        "Confidence":             ref_lig.get("Confidence", ""),
    })

    local_cifs = load_local_cifs()
    fetch_targets = [(f"TGT_{p.upper()}", p.upper()) for p in TARGET_PDBS]
    all_targets = fetch_targets + local_cifs
    rcsb_ids_upper = [p.upper() for p in TARGET_PDBS]

    for obj_name, source_id in all_targets:
        log("-" * 60)
        log(f"Processing: {source_id}")

        pdb_upper = source_id.upper()
        lig_info = ligand_map.get(pdb_upper, {})
        lig_type = lig_info.get("Ligand_type", "Unknown")
        pic      = lig_info.get("pIC", "")
        prob     = lig_info.get("Probability", "")
        conf     = lig_info.get("Confidence", "")

        if pdb_upper in rcsb_ids_upper:
            if obj_name not in cmd.get_names("objects"):
                try:
                    cmd.fetch(pdb_upper, obj_name, async_=0, path=PDB_DIR)
                except Exception as e:
                    log(f"WARNING: Could not fetch {pdb_upper}: {e}. Skipping.")
                    results.append({
                        "PDB":                    pdb_upper,
                        "GLP1R_chain":            "N/A",
                        "RMSD_superposition":     "FETCH_FAILED",
                        "ARG380_distance":        "N/A",
                        "LYS346_distance":        "N/A",
                        "LYS346_target_residue":  "N/A",
                        "Agonist/Antagonist/Apo": category_map.get(pdb_upper, "Unknown"),
                        "Ligand_type":            lig_type,
                        "pIC":                    pic,
                        "Probability":            prob,
                        "Confidence":             conf,
                    })
                    continue
        else:
            if obj_name not in cmd.get_names("objects"):
                log(f"WARNING: {source_id} not available as object '{obj_name}'. Skipping.")
                results.append({
                    "PDB":                    pdb_upper,
                    "GLP1R_chain":            "N/A",
                    "RMSD_superposition":     "NOT_AVAILABLE",
                    "ARG380_distance":        "N/A",
                    "LYS346_distance":        "N/A",
                    "LYS346_target_residue":  "N/A",
                    "Agonist/Antagonist/Apo": category_map.get(pdb_upper, "Unknown"),
                    "Ligand_type":            lig_type,
                    "pIC":                    pic,
                    "Probability":            prob,
                    "Confidence":             conf,
                })
                continue

        tgt_chain = find_glp1r_chain(obj_name)
        if tgt_chain is None:
            log(f"WARNING: Could not identify GLP-1R chain in {source_id}. Skipping.")
            results.append({
                "PDB":                    pdb_upper,
                "GLP1R_chain":            "N/A",
                "RMSD_superposition":     "NO_RECEPTOR_CHAIN",
                "ARG380_distance":        "N/A",
                "LYS346_distance":        "N/A",
                "LYS346_target_residue":  "N/A",
                "Agonist/Antagonist/Apo": category_map.get(pdb_upper, "Unknown"),
                "Ligand_type":            lig_type,
                "pIC":                    pic,
                "Probability":            prob,
                "Confidence":             conf,
            })
            cmd.delete(obj_name)
            continue

        log(f"GLP-1R chain identified: {tgt_chain}")

        tgt_sel = f"{obj_name} and chain {tgt_chain} and polymer.protein"
        ref_sel = f"{ref_pdb} and chain {ref_chain} and polymer.protein"

        try:
            super_result = cmd.super(tgt_sel, ref_sel)
            rmsd = round(super_result[0], 3)
            n_atoms = super_result[1]
            log(f"RMSD: {rmsd} A ({n_atoms} atoms aligned)")
        except Exception as e:
            log(f"WARNING: Superimposition failed for {source_id}: {e}")
            results.append({
                "PDB":                    pdb_upper,
                "GLP1R_chain":            tgt_chain,
                "RMSD_superposition":     "SUPER_FAILED",
                "ARG380_distance":        "N/A",
                "LYS346_distance":        "N/A",
                "LYS346_target_residue":  "N/A",
                "Agonist/Antagonist/Apo": category_map.get(pdb_upper, "Unknown"),
                "Ligand_type":            lig_type,
                "pIC":                    pic,
                "Probability":            prob,
                "Confidence":             conf,
            })
            cmd.delete(obj_name)
            continue

        arg380_dist = measure_arg_with_offset(obj_name, tgt_chain, ref_pdb, ref_chain)
        lys346_dist, lys346_target_res = measure_lys_with_offset(
            obj_name, tgt_chain, ref_pdb, ref_chain
        )

        log(
            "Distances - ARG380: {} A, LYS346: {} A (target residue: {})".format(
                arg380_dist if arg380_dist is not None else "N/A",
                lys346_dist if lys346_dist is not None else "N/A",
                lys346_target_res,
            )
        )

        results.append({
            "PDB":                    pdb_upper,
            "GLP1R_chain":            tgt_chain,
            "RMSD_superposition":     rmsd,
            "ARG380_distance":        arg380_dist if arg380_dist is not None else "N/A",
            "LYS346_distance":        lys346_dist if lys346_dist is not None else "N/A",
            "LYS346_target_residue":  lys346_target_res,
            "Agonist/Antagonist/Apo": category_map.get(pdb_upper, "Unknown"),
            "Ligand_type":            lig_type,
            "pIC":                    pic,
            "Probability":            prob,
            "Confidence":             conf,
        })

        cmd.delete(obj_name)

    fieldnames = [
        "PDB","Chain","RMSD","ARG380","LYS346",
        "Residue","Type","Ligand","pIC","Probability","Confidence",
    ]

    log("Writing results to CSV...")
    with open(OUTPUT_CSV, "w", newline="", encoding="utf-8") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        for row in results:
            writer.writerow({
                "PDB":        row.get("PDB", ""),
                "Chain":      row.get("GLP1R_chain", ""),
                "RMSD":       row.get("RMSD_superposition", ""),
                "ARG380":     row.get("ARG380_distance", ""),
                "LYS346":     row.get("LYS346_distance", ""),
                "Residue":    row.get("LYS346_target_residue", ""),
                "Type":       row.get("Agonist/Antagonist/Apo", ""),
                "Ligand":     row.get("Ligand_type", ""),
                "pIC":        row.get("pIC", ""),
                "Probability": row.get("Probability", ""),
                "Confidence":  row.get("Confidence", ""),
            })

    log(f"Analysis complete. Results saved to {OUTPUT_CSV}")
    print_results_table(results)

run_analysis()

python end
