#!/usr/bin/env bash
# Single-script workflow to download ODAC25 Val-Filtered (12 GB, CC-BY-4.0),
# extract a compact .extxyz subset (mof + mof_plus_adsorbate), and verify schema.
#
# Usage:
#   ./scripts/00_fetch_and_verify_odac25.sh [--max-frames <N>] [--skip-download]
#
# Environment variables (optional):
#   MAX_FRAMES       Maximum adsorbate+MOF frames to extract (default: 120)
#   MAX_ATOMS        Maximum atoms per frame (default: 500)

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${REPO_ROOT}"

ODAC25_VAL_URL="https://dl.fbaipublicfiles.com/dac/odac25/20250918/odac25_filtered_val.tar.gz"
RAW_DIR="data/raw/odac25"
TAR_FILE="${RAW_DIR}/odac25_filtered_val.tar.gz"
EXTRACT_DIR="${RAW_DIR}/val_filtered"
OUT_EXTXYZ="${RAW_DIR}/odac25_val_sample.extxyz"

MAX_FRAMES="${MAX_FRAMES:-120}"
MAX_ATOMS="${MAX_ATOMS:-500}"
SKIP_DOWNLOAD="false"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --max-frames)
      MAX_FRAMES="$2"
      shift 2
      ;;
    --skip-download)
      SKIP_DOWNLOAD="true"
      shift
      ;;
    -h|--help)
      sed -n '2,12p' "$0"
      exit 0
      ;;
    *)
      echo "[ERROR] Unknown argument: $1" >&2
      exit 1
      ;;
  esac
done

echo "=== [1/4] Checking Python dependencies ==="
python3 - <<'EOF'
import importlib.util
for pkg in ("ase", "numpy"):
    try:
        importlib.import_module(pkg)
    except ImportError as exc:
        raise SystemExit(
            f"[ERROR] Missing required package '{pkg}'. Install with: pip install ase numpy"
        ) from exc

has_fairchem = importlib.util.find_spec("fairchem") is not None
has_ase_lmdb = importlib.util.find_spec("ase_db_backends") is not None
if not (has_fairchem or has_ase_lmdb):
    raise SystemExit(
        "[ERROR] Reading .aselmdb requires 'fairchem-core' or 'ase-db-backends'.\n"
        "Install one of them with:\n"
        "  pip install fairchem-core\n"
        "or (lightweight):\n"
        "  pip install ase-db-backends"
    )
print(f"[OK] Reader available (fairchem-core={has_fairchem}, ase-db-backends={has_ase_lmdb})")
EOF

mkdir -p "${RAW_DIR}" "${EXTRACT_DIR}"

echo "=== [2/4] Downloading & unpacking ODAC25 Val-Filtered (12 GB) ==="
if [[ "${SKIP_DOWNLOAD}" == "false" ]]; then
  echo "[INFO] Downloading ${ODAC25_VAL_URL} (resumable with curl -C -)..."
  curl -L -C - --progress-bar -o "${TAR_FILE}" "${ODAC25_VAL_URL}"
fi

if [[ -z "$(find "${EXTRACT_DIR}" -name '*.aselmdb' -print -quit 2>/dev/null)" ]]; then
  echo "[INFO] Extracting ${TAR_FILE} -> ${EXTRACT_DIR}..."
  tar -xzf "${TAR_FILE}" -C "${EXTRACT_DIR}"
else
  echo "[OK] Found existing .aselmdb files in ${EXTRACT_DIR}, skipping tar extraction."
fi

echo "=== [3/4] Extracting up to ${MAX_FRAMES} H2O/CO2 frames + matching empty MOFs ==="
python3 -u - "${EXTRACT_DIR}" "${OUT_EXTXYZ}" "${MAX_FRAMES}" "${MAX_ATOMS}" <<'EOF'
import sys
from pathlib import Path
import numpy as np
from ase.io import write

extract_dir = Path(sys.argv[1])
out_extxyz = Path(sys.argv[2])
max_frames = int(sys.argv[3])
max_atoms = int(sys.argv[4])

try:
    from fairchem.core.datasets import AseDBDataset
    use_fairchem = True
except ImportError:
    from ase.db import connect
    use_fairchem = False


def iter_aselmdb_dir(folder: Path):
    if not folder.exists():
        return
    if use_fairchem:
        ds = AseDBDataset({"src": str(folder)})
        for idx in range(len(ds)):
            yield ds.get_atoms(idx)
    else:
        for db_path in sorted(folder.rglob("*.aselmdb")):
            db = connect(str(db_path), readonly=True)
            for row in db.select():
                atoms = row.toatoms()
                if getattr(row, "data", None):
                    atoms.info.update(row.data)
                if atoms.info.get("energy") is None and getattr(row, "energy", None) is not None:
                    atoms.info["energy"] = float(row.energy)
                if "forces" not in atoms.arrays and getattr(row, "forces", None) is not None:
                    atoms.arrays["forces"] = np.asarray(row.forces, dtype=float)
                yield atoms


# Locate mof_plus_adsorbate and mof directories inside extract_dir
ads_dirs = sorted([p for p in extract_dir.rglob("mof_plus_adsorbate") if p.is_dir()])
mof_dirs = sorted([p for p in extract_dir.rglob("mof") if p.is_dir()])
if not ads_dirs:
    raise SystemExit(f"[ERROR] Could not find 'mof_plus_adsorbate' directory under {extract_dir}")

print(f"[INFO] Scanning {ads_dirs[0]} for balanced H2O + CO2 frames across diverse MOFs...", flush=True)
extracted = []
selected_mof_names = set()
mof_to_sids = {}
h2o_low_fmax = {}    # sid -> (fmax, atoms)
h2o_high_fmax = {}   # sid -> (fmax, atoms)
co2_low_fmax = {}    # sid -> (fmax, atoms)
co2_high_fmax = {}   # sid -> (fmax, atoms)
multi_guest_frames = []

target_h2o_sids = max(15, max_frames // 4)
target_co2_sids = max(10, max_frames // 6)

for idx, atoms in enumerate(iter_aselmdb_dir(ads_dirs[0])):
    if idx > 0 and idx % 10000 == 0:
        print(
            f"[INFO] Scanned {idx} entries | H2O_sids={len(h2o_low_fmax)} "
            f"| CO2_sids={len(co2_low_fmax)} | multi_guest={len(multi_guest_frames)}...",
            flush=True,
        )
    if idx >= 80000:
        break
    if len(atoms) > max_atoms:
        continue

    nh2o = int(atoms.info.get("nh2o", 0))
    nco2 = int(atoms.info.get("nco2", 0))
    nads = int(atoms.info.get("nads", nh2o + nco2))
    if nh2o == 0 and nco2 == 0:
        continue

    # Once CO2 quota is full, skip pure-CO2 entries to reach H2O entries faster
    if nh2o == 0 and len(co2_low_fmax) >= target_co2_sids and nads < 2:
        continue

    mof_name = str(atoms.info.get("mof_name", f"mof_{idx}"))
    sid = str(atoms.info.get("sid", f"sid_{idx}"))

    sids_for_mof = mof_to_sids.setdefault(mof_name, set())
    if sid not in sids_for_mof and len(sids_for_mof) >= 3:
        continue
    sids_for_mof.add(sid)

    energy = atoms.info.get("energy")
    if energy is None or "forces" not in atoms.arrays:
        continue

    fmax = float(np.max(np.linalg.norm(atoms.arrays["forces"], axis=1)))
    atoms.info["energy"] = float(energy)
    atoms.info["system_id"] = mof_name

    if nads >= 2 and len(multi_guest_frames) < 25:
        multi_guest_frames.append(atoms)

    if nh2o >= 1:
        if sid not in h2o_low_fmax or fmax < h2o_low_fmax[sid][0]:
            h2o_low_fmax[sid] = (fmax, atoms)
        if sid not in h2o_high_fmax or fmax > h2o_high_fmax[sid][0]:
            h2o_high_fmax[sid] = (fmax, atoms)
    elif nco2 >= 1:
        if sid not in co2_low_fmax or fmax < co2_low_fmax[sid][0]:
            co2_low_fmax[sid] = (fmax, atoms)
        if sid not in co2_high_fmax or fmax > co2_high_fmax[sid][0]:
            co2_high_fmax[sid] = (fmax, atoms)

    h2o_eq = sum(1 for fm, _ in h2o_low_fmax.values() if fm <= 0.05)
    co2_eq = sum(1 for fm, _ in co2_low_fmax.values() if fm <= 0.05)
    if (
        len(h2o_low_fmax) >= target_h2o_sids
        and h2o_eq >= 8
        and len(co2_low_fmax) >= target_co2_sids
        and co2_eq >= 5
        and len(multi_guest_frames) >= 6
    ):
        break

# Interleave H2O (first priority for permanent dipole) and CO2 frames
h2o_sorted = sorted(h2o_low_fmax.items(), key=lambda kv: kv[1][0])
co2_sorted = sorted(co2_low_fmax.items(), key=lambda kv: kv[1][0])

for sid, (_, a) in h2o_sorted:
    extracted.append(a)
    selected_mof_names.add(a.info["system_id"])
for sid, (_, a) in co2_sorted:
    if len(extracted) >= max_frames:
        break
    extracted.append(a)
    selected_mof_names.add(a.info["system_id"])
for a in multi_guest_frames:
    if len(extracted) >= max_frames:
        break
    extracted.append(a)
    selected_mof_names.add(a.info["system_id"])
for sid, (_, a) in list(h2o_high_fmax.items()) + list(co2_high_fmax.items()):
    if len(extracted) >= max_frames:
        break
    extracted.append(a)
    selected_mof_names.add(a.info["system_id"])
extracted = extracted[:max_frames]

# Pull matching empty MOF reference frames for Category A (capped at 15,000 rows)
if mof_dirs and selected_mof_names:
    print(f"[INFO] Matching empty MOF frames from {mof_dirs[0]}...", flush=True)
    matched_empty = 0
    seen_empty = set()
    fallback_empty = []
    for m_idx, atoms in enumerate(iter_aselmdb_dir(mof_dirs[0])):
        if m_idx >= 15000:
            print("[INFO] Reached 15,000 row scan cap for val/mof.", flush=True)
            break
        mof_name = str(atoms.info.get("mof_name", atoms.info.get("name", f"mof_{m_idx}")))
        if len(atoms) > max_atoms or mof_name in seen_empty:
            continue
        energy = atoms.info.get("energy")
        if energy is None or "forces" not in atoms.arrays:
            continue
        atoms.info["energy"] = float(energy)
        atoms.info["system_id"] = mof_name
        if mof_name in selected_mof_names:
            extracted.append(atoms)
            seen_empty.add(mof_name)
            matched_empty += 1
            if matched_empty >= 10:
                break
        elif len(fallback_empty) < 4:
            seen_empty.add(mof_name)
            fallback_empty.append(atoms)
    if matched_empty == 0 and fallback_empty:
        extracted.extend(fallback_empty)
        matched_empty = len(fallback_empty)
        print(f"[INFO] Added {matched_empty} fallback empty MOF frames.", flush=True)
    else:
        print(f"[OK] Added {matched_empty} matching empty MOF frames.", flush=True)

if not extracted:
    raise SystemExit("[ERROR] No matching frames extracted.")

for a in extracted:
    a.calc = None  # Avoid extxyz KeyError when energy/forces are stored in info/arrays

write(out_extxyz, extracted, format="extxyz")
print(f"[OK] Exported {len(extracted)} total frames -> {out_extxyz}", flush=True)
EOF

echo "=== [4/4] Verifying extracted dataset parameters & host/guest schema ==="
PYTHONPATH="${REPO_ROOT}/src:${PYTHONPATH:-}" python3 - "${OUT_EXTXYZ}" <<'EOF'
import sys
import numpy as np
from ase.io import read
from mof_polar.io.schema import detect_guest_molecules, min_interatomic_distance

extxyz_path = sys.argv[1]
frames = read(extxyz_path, index=":")

n_frames = len(frames)
pbc_ok = 0
energy_ok = 0
forces_ok = 0
overlap_count = 0
guest_frame_count = 0
empty_host_count = 0
fmax_vals = []
atom_counts = []

for atoms in frames:
    atom_counts.append(len(atoms))
    if np.all(atoms.get_pbc()) and atoms.cell.volume > 1e-6:
        pbc_ok += 1
    try:
        _ = atoms.get_potential_energy()
        energy_ok += 1
    except Exception:
        if "energy" in atoms.info:
            energy_ok += 1
    try:
        f = np.asarray(atoms.get_forces())
        if f.shape == (len(atoms), 3):
            forces_ok += 1
            fmax_vals.append(float(np.max(np.linalg.norm(f, axis=1))))
    except Exception:
        if "forces" in atoms.arrays:
            f = np.asarray(atoms.arrays["forces"])
            if f.shape == (len(atoms), 3):
                forces_ok += 1
                fmax_vals.append(float(np.max(np.linalg.norm(f, axis=1))))
    if min_interatomic_distance(atoms) < 0.75:
        overlap_count += 1

    _, _, groups = detect_guest_molecules(atoms)
    if len(groups) > 0:
        guest_frame_count += 1
    else:
        empty_host_count += 1

print("\n--- ODAC25 Val-Filtered Sample Audit ---")
print(f"Total frames         : {n_frames}")
print(f"Atoms per frame      : min={min(atom_counts)}, max={max(atom_counts)}")
print(f"Valid 3D PBC & cell  : {pbc_ok}/{n_frames}")
print(f"Reference energy     : {energy_ok}/{n_frames}")
print(f"Reference forces     : {forces_ok}/{n_frames}")
if fmax_vals:
    print(f"fmax range (eV/A)    : min={min(fmax_vals):.4f}, max={max(fmax_vals):.4f}")
print(f"Frames with guests   : {guest_frame_count}")
print(f"Empty host frames    : {empty_host_count}")
print(f"Overlap (<0.75 A)    : {overlap_count}")

if pbc_ok == 0 or energy_ok == 0 or forces_ok == 0:
    raise SystemExit("[ERROR] Verification failed: missing PBC, energy, or forces.")
print("[PASS] ODAC25 sample passed extraction and verification.")
EOF
