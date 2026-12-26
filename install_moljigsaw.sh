#!/usr/bin/env bash
# Install the Molecular Jigsaw Education v1.2 complete conservation and evidence-integration package.
set -euo pipefail
ARCHIVE="${1:-MolJ_Edu_v1.2.zip}"
if [[ ! -f "$ARCHIVE" ]]; then
    echo "Archive not found: $ARCHIVE"
    echo "Usage: bash install_moljigsaw.sh /path/to/MolJ_Edu_v1.2.zip"
    exit 1
fi
ARCHIVE="$(cd "$(dirname "$ARCHIVE")" && pwd)/$(basename "$ARCHIVE")"
DEST="${MOLJ_INSTALL_DIR:-$HOME/Molecular_Jigsaw_v1.2}"
if [[ -e "$DEST" ]]; then
    echo "Destination already exists: $DEST"
    echo "Choose a new one with MOLJ_INSTALL_DIR=/path/to/new_directory."
    exit 1
fi
mkdir -p "$DEST"
unzip -q "$ARCHIVE" -d "$DEST"
cd "$DEST/Molecular_Jigsaw"
PYTHON="${MOLJ_PYTHON:-python3}"
"$PYTHON" -m venv .venv
. .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e ".[gui,structure,test]"
python -m pytest -q
moljigsaw --version
moljigsaw assembly-probability vamp2 --pair SNAP25 Synaptophysin --out "$DEST/VAMP2_probability"
moljigsaw evidence-probability vamp2 examples/evidence/vamp2_measurements.csv --pair SNAP25 Synaptophysin --condition "Matched VAMP2 teaching assay" --out "$DEST/VAMP2_evidence"
moljigsaw conservation haemoglobin "$DEST/Haemoglobin_conservation"
echo "Installed at: $DEST/Molecular_Jigsaw"
echo "Demo outputs: $DEST/VAMP2_probability and $DEST/VAMP2_evidence; $DEST/Haemoglobin_conservation"
if [[ "${MOLJ_NO_GUI:-0}" == 1 ]]; then exit 0; fi
exec moljigsaw-gui
