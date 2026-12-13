#!/usr/bin/bash
#SBATCH -p stajichlab -n 2 --mem 16G -t 02:00:00 -J nii_cc_events
#SBATCH --out /bigdata/stajichlab/jstajich/projects/NovInvenio_Investigations/studies/eukaryotes/zoosporic_holozoa_vs_dikarya/analysis/cell_cycle_events/run_cell_cycle_events.%j.log
# Event-based co-loss analysis. Absolute paths only (no BASH_SOURCE; see ~/.claude/CLAUDE.md).
set -euo pipefail
NII=/bigdata/stajichlab/jstajich/projects/NovInvenio_Investigations
A=$NII/studies/eukaryotes/zoosporic_holozoa_vs_dikarya/analysis/cell_cycle_events
PY=$NII/.pixi/envs/default/bin/python3
mkdir -p "$A/outputs/gain3" "$A/outputs/gain1"
$PY "$A/cell_cycle_events.py" --gain-cost 3 --out "$A/outputs/gain3/"
$PY "$A/cell_cycle_events.py" --gain-cost 1 --out "$A/outputs/gain1/"
