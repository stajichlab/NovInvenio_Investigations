#!/usr/bin/bash
#SBATCH -p stajichlab -n 2 --mem 16G -t 04:00:00 -J nii_cc_events2
#SBATCH --out /bigdata/stajichlab/jstajich/projects/NovInvenio_Investigations/studies/eukaryotes/zoosporic_holozoa_vs_dikarya/analysis/cell_cycle_events/run_cell_cycle_events_v2.%j.log
# Sensitivity: Capsowcz and Sphaarct (low-completeness proteomes) treated as missing data; 20000 permutations.
set -euo pipefail
NII=/bigdata/stajichlab/jstajich/projects/NovInvenio_Investigations
A=$NII/studies/eukaryotes/zoosporic_holozoa_vs_dikarya/analysis/cell_cycle_events
PY=$NII/.pixi/envs/default/bin/python3
mkdir -p "$A/outputs/gain3_nocapsph"
$PY "$A/cell_cycle_events.py" --gain-cost 3 --missing Capsowcz,Sphaarct --perm 20000 --out "$A/outputs/gain3_nocapsph/"
