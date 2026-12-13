#!/usr/bin/bash
#SBATCH -p stajichlab -n 8 --mem 32G -t 02:00:00 -J nii_cc_controls
#SBATCH --out /bigdata/stajichlab/jstajich/projects/NovInvenio_Investigations/studies/eukaryotes/zoosporic_holozoa_vs_dikarya/analysis/cell_cycle_events/run_controls.%j.log
# Same settings as analysis/enrichment/run_enrichment.sh (gain) and run_enrichment_loss.sh (loss),
# with the cell-cycle control table. Reuses that run's mmseqs background cache. Absolute paths only.
set -euo pipefail
NII=/bigdata/stajichlab/jstajich/projects/NovInvenio_Investigations
TOOL=$NII/studies/fungi/zoosporic_dikarya/analysis/enrichment
PY=$NII/.pixi/envs/default/bin/python3
NAME=zoosporic_holozoa_vs_dikarya
S=$NII/studies/eukaryotes/$NAME
A=$S/analysis/cell_cycle_events
export SCRATCH="${SCRATCH:?SCRATCH must be set (run under SLURM)}"
mkdir -p "$A/outputs"
COMMON="--results $NII/results/$NAME --config $S/config.csv --annotations $S/annotations --study $NAME --cache-dir $S/analysis/enrichment/outputs/cache --threads 8 --pfam-dat /srv/projects/db/pfam/2026-01-27-Pfam38.2/Pfam-A.hmm.dat --interpro-entries /srv/projects/db/interproscan/6.0.0/110.0/interpro/110.0/entries.json --controls $A/cell_cycle_controls.tsv --universe proteome --cluster-background"
$PY "$TOOL/enrich_novelties_v2.py" $COMMON --ingroup-min-frac 0.75 \
    --out-dir "$A/outputs/controls_gain" > "$A/outputs/run_controls_gain.log" 2>&1
$PY "$TOOL/enrich_novelties_v2.py" $COMMON --direction loss --ingroup-min-frac 0.75 --other-max-frac 0.0 \
    --out-dir "$A/outputs/controls_loss" > "$A/outputs/run_controls_loss.log" 2>&1
