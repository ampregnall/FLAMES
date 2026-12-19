#!/usr/bin/env bash
# Annotate credset_variants.vcf with a local VEP cache and CADD file.
# Usage: run_vep.sh VEP_CACHE CADD_SNVS OUTPUT
# Runs `vep` from the PATH, or set VEP to another command, for example:
#   VEP="apptainer exec -B /data docker://ensemblorg/ensembl-vep:release_113.4 vep"
set -euo pipefail

[[ $# == 3 ]] || { echo "Usage: $0 VEP_CACHE CADD_SNVS OUTPUT" >&2; exit 1; }
[[ -d "$1" ]] || { echo "$1 isn't a folder" >&2; exit 1; }
[[ -f "$2" && -f "$2.tbi" ]] || { echo "$2 or its .tbi index doesn't exist" >&2; exit 1; }

# --safe stops VEP if it can't load CADD. Otherwise every score would be blank.
${VEP:-vep} --input_file "$(cd "$(dirname "$0")" && pwd)/credset_variants.vcf" --format vcf \
    --output_file "$3" --tab --force_overwrite --no_stats \
    --cache --offline --dir_cache "$1" --species homo_sapiens --assembly GRCh38 \
    --safe --plugin "CADD,snv=$2" \
    --fields "Uploaded_variation,Gene,IMPACT,CADD_PHRED"
