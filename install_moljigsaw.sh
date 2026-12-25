#!/usr/bin/env bash
set -euo pipefail
ARCHIVE="${1:-$HOME/Downloads/MolJ_Edu_v1.2.zip}"
DEST="${2:-$HOME/Downloads/MolJ_v12}"
[[ -f "$ARCHIVE" ]] || { echo "Archive not found: $ARCHIVE" >&2; exit 1; }
mkdir -p "$DEST"
DEST="$(cd "$DEST" && pwd)"
[[ ! -e "$DEST/Molecular_Jigsaw" ]] || { echo 'Choose a new destination; existing installation will not be overwritten.' >&2; exit 1; }
unzip -q "$ARCHIVE" -d "$DEST"
cd "$DEST/Molecular_Jigsaw"
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e '.[structure,test,gui]'
python -m pytest -q
moljigsaw list
moljigsaw pack haemoglobin "$DEST/haemoglobin_pack" --accessible --solid
moljigsaw probability quality_control --out "$DEST/probability_pack"
echo "Materials saved in $DEST"
if [[ "${MOLJ_NO_GUI:-0}" != 1 ]]; then moljigsaw-gui; fi
