# Comparing local VEP and CADD annotations with the APIs

`compare.py` scores the same credible sets twice with FLAMES' own functions: once with the live Ensembl VEP and CADD APIs, and once with a VEP table (`--variant_annotations`). It then checks that `VEP_sum`, `VEP_max`, `CADD_sum` and `CADD_max` are the same for every gene.

## Quick check

This uses `vep.tab`, a table that is already in this folder, so you don't need VEP, CADD, or FLAMES' annotation data. You need internet access and [pixi](https://pixi.sh). From the top folder of the repository:

```bash
pixi run python tests/api_comparison/compare.py
```

It takes about two minutes, and lists any genes that differ. **Expect one difference, APOC1**, which is [explained below](#result-on-2026-12-19). The exit code is 0 if every score is the same, and 1 if any differ. The scores of every gene are written to `api_comparison.csv` (change this with `--output`).

## Full check, with your own VEP and CADD files

This also tests your VEP setup. You need:

- VEP with its CADD plugin. We used the `ensemblorg/ensembl-vep:release_113.4` image, which includes it.
- A GRCh38 VEP cache for the same release as VEP.
- CADD **v1.6** for GRCh38, `whole_genome_SNVs.tsv.gz` and its `.tbi` index, from the [CADD downloads page](https://cadd.gs.washington.edu/download). FLAMES' API calls use v1.6, so other versions give different scores.

```bash
tests/api_comparison/run_vep.sh /path/to/vep_cache /path/to/whole_genome_SNVs.tsv.gz my_vep.tab
pixi run python tests/api_comparison/compare.py --table my_vep.tab
```

If VEP is in a container, set `VEP` to the command that runs it. Make sure that the container can see this repository, the cache, and the CADD file:

```bash
export VEP="apptainer exec -B /path/to/data docker://ensemblorg/ensembl-vep:release_113.4 vep"
```

`run_vep.sh` doesn't need internet access, but `compare.py` does. If your compute nodes are offline, run `compare.py` somewhere else with the table.

## Result on 2026-12-19

| | |
|---|---|
| VEP table | VEP 113, CADD v1.6 |
| APIs | Ensembl 116, CADD v1.6 |
| Compared | 9 loci, 62 variants, 99 genes |
| `CADD_sum`, `CADD_max` | Same for all 99 genes |
| `VEP_sum`, `VEP_max` | Same for 98 genes. APOC1 differs |
| Time | 46 to 107 s with the APIs, and 0.06 s with the table (not counting VEP) |

**Why APOC1 differs:** the two Ensembl releases have different transcripts. VEP counts a variant as upstream of a gene if it's within 5 kb. Release 116 has an APOC1 transcript, ENST00000876409, that starts 1.1 kb before the others. That puts two more APOE variants within 5 kb of the gene:

| Variant | Distance to APOC1 in 113 | In 116 |
|---|---|---|
| 19:44908684:T:C (rs429358) | 5.6 kb, not counted | 4.4 kb, counted |
| 19:44908822:C:T (rs7412) | 5.4 kb, not counted | 4.3 kb, counted |

This changes `VEP_sum` from 0.02 to 0.10, and `VEP_max` from 0.02 to 0.05. FLAMES' own calculation is the same.

**TP53 was skipped**, because VEP timed out every time on its variant (17:7676154:G:C) and it isn't in `vep.tab`. The full check, with a local cache, should include it.

## What is in this folder

| File | Contents |
|---|---|
| `loci/example_locus_*.tsv` | The credible sets in `example_data/locus_files`, lifted over from GRCh37 to GRCh38 |
| `loci/{GENE}.tsv` | Well-known variants in or near APOE, HFE, LDLR, LPL, PCSK9 and TP53, to include coding variants. Their probabilities are made up |
| `credset_variants.vcf` | All of these variants, with the reference allele first |
| `vep.tab` | VEP 113 output for these variants, with CADD v1.6 scores |
| `run_vep.sh` | Makes a table like `vep.tab` from a local cache and CADD file |
| `compare.py` | Runs the comparison |

`vep.tab` was made with VEP's connection to Ensembl's public database, not with a local cache, and with only the CADD rows for these variants. The TP53 variant is missing from it. CADD scores are free for non-commercial use only.

## What this doesn't test

- **Indels:** all of these variants are SNVs. The CADD SNV file has no scores for indels, so a table made with it counts them as 0 for CADD.
- **Other FLAMES annotations and the final prediction:** only the VEP and CADD scores are compared.
- **Missing variants:** a locus is skipped if any of its variants aren't in the table. `tests/test_variant_annotations.py` covers how FLAMES handles those.

The genes are all Ensembl genes within 100 kb of the credible set. FLAMES chooses genes differently, but that doesn't change how each gene is scored.

## If the scores differ

The VEP API always uses the newest Ensembl release, so gene and transcript changes can cause real differences in `VEP_sum` and `VEP_max` as your table gets older. Check the consequences of those variants on the Ensembl website first. Differences in `CADD_sum` or `CADD_max` usually mean a different CADD version or genome build. For example, CADD v1.7 gives different scores from the API's v1.6: for these 63 variants, the correlation was 0.97, the median difference was 0.7, and the largest was 7.8.

To try other loci, put tab-separated files with the columns `chr`, `pos`, `a1`, `a2` and `prob1` (GRCh38) in a folder, make a VEP table for those variants, and give both to `compare.py` with `--loci` and `--table`.
