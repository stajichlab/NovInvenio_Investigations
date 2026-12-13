#!/usr/bin/bash
#SBATCH -p stajichlab -n 16 --mem 32G -t 06:00:00 -J nii_busco
#SBATCH --out /bigdata/stajichlab/jstajich/projects/NovInvenio_Investigations/studies/eukaryotes/zoosporic_holozoa_vs_dikarya/analysis/busco_check/run_busco.%j.log
# BUSCO completeness of the 32 input proteomes (protein mode, eukaryota_odb10, offline).
# Absolute paths only (no BASH_SOURCE; see ~/.claude/CLAUDE.md). Work in node-local $SCRATCH.
set -uo pipefail
set +e
# The busco module runs 'conda activate --stack', which the batch conda rejects. Use the env directly.
E=/opt/linux/rocky/8.x/x86_64/pkgs/busco/5.8.0
export PATH=$E/bin:$PATH
BUSCO="$E/bin/python3 $E/bin/busco"
S=/bigdata/stajichlab/jstajich/projects/NovInvenio_Investigations/studies/eukaryotes/zoosporic_holozoa_vs_dikarya
O=$S/analysis/busco_check/outputs
W=${SCRATCH:?}
mkdir -p "$O"
cd "$W"
for f in "$S"/data_dir/pep/*.pep.fa; do
  n=$(basename "$f" .pep.fa)
  if [ -s "$O/$n.short_summary.txt" ]; then continue; fi
  $BUSCO -i "$f" -m proteins -l eukaryota_odb10 --offline --download_path /srv/projects/db/BUSCO/v10 \
        -c 16 -o "$n" --out_path "$W" -f > "$W/$n.log" 2>&1
  if ls "$W/$n"/short_summary*.txt > /dev/null 2>&1; then
    cp "$W/$n"/short_summary*.txt "$O/$n.short_summary.txt"
    gzip -c "$W/$n"/run_eukaryota_odb10/full_table.tsv > "$O/$n.full_table.tsv.gz"
  else
    echo "BUSCO FAILED for $n; see log" >&2; cp "$W/$n.log" "$O/$n.failed.log"
  fi
  rm -rf "$W/$n"
done
