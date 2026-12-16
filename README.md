# adamixture-nextflow

Estimates the ancestry of your samples with supervised
[ADAMIXTURE](https://github.com/AI-sandbox/ADAMIXTURE). You give it a VCF or BCF and a labelled
reference panel. It runs in containers, locally or on Seqera Platform.

**The default is human.** For any other species you need to adjust the settings: see
[Other species](#other-species).

```bash
nextflow run embedbio/adamixture-nextflow -profile docker \
    --input samples.vcf.gz --ref_panel path/to/panel --outdir results
```

| Step | What it does |
|---|---|
| `VCF_TO_PANEL_BED` | VCF/BCF to PLINK, keeping the panel's SNPs under the panel's names |
| `MERGE_WITH_REF_PANEL` | Drops samples already in the panel, merges, writes the `.pop` labels |
| `ADAMIXTURE_SUPERVISED` | Runs `adamixture-supervised`; K is the number of panel populations |
| `LABEL_RESULTS` | Writes a CSV of your samples with named populations |

## Inputs

**Samples**: one `.bcf`, `.vcf` or `.vcf.gz` holding all samples, on the same genome build as the
panel. Set low-confidence genotypes to missing before running. Only biallelic SNPs outside chrX are used.

**Reference panel**: `panel.bed`, `panel.bim`, `panel.fam` and `panel.pop`. The `.pop` has one
population label (no spaces) per line, in `.fam` order. Every panel sample needs a label, and SNP IDs must be unique.
SNPs are matched on chromosome, position and alleles, so the IDs themselves can be anything.

| Parameter | |
|---|---|
| `input` | Required. VCF or BCF with your samples |
| `ref_panel` | Required. PLINK prefix (or `.bed` path) of the panel |
| `outdir` | Required. Results folder |
| `ref_pop` | Population labels, if not at `<ref_panel>.pop` |
| `pruned_snps` | List of panel SNP IDs to use (`.prune.in`). Set it if the panel is not already LD-pruned |
| `chrom_map` | CSV `old,new`, input chromosome names to panel names. Not needed for a `chr` prefix alone |
| `plink_species` | Default human. For other species, see [Other species](#other-species) |
| `samples` | Only analyse these sample IDs, one per line |
| `min_snp_overlap` | Fail if less than this fraction of panel SNPs is in the input. Default 0.5 |
| `run_name`, `seed`, `adamixture_args` | See `nextflow_schema.json` |

## Other species

PLINK assumes human chromosomes (1-22, X, Y) unless told otherwise. With the wrong setting, it can
treat autosomes as sex chromosomes or reject them.

- **Cow, dog, horse, mouse, rice or sheep**: set `plink_species`, for example `--plink_species dog`.
- **Any other species**: PLINK has no ready-made setting. In `modules/adamixture.nf`, replace the
  `species` flag in both `VCF_TO_PANEL_BED` and `MERGE_WITH_REF_PANEL` with `--chr-set <number of autosomes>`.
- If the input and panel name their chromosomes differently, also set `chrom_map`.
- Only chrX is excluded automatically. Remove any other sex chromosomes (such as chrZ and chrW in
  birds) from the panel.

## Outputs

| File | |
|---|---|
| `<run>.ancestry.csv` | Ancestry fractions of each of your samples |
| `adamixture/<run>.<K>.{Q,P,png}` | Raw ADAMIXTURE output, panel samples first |
| `adamixture/<run>.merged.{fam,pop}` | Sample and label of each `.Q` row |
| `qc/<run>.snp_overlap.tsv` | How many panel SNPs the input contains |
| `qc/<run>.in_ref_panel_dropped.txt` | Your samples that were dropped because the panel has them |

## Run on Seqera Platform

1. Launchpad > Add pipeline, with this repository's URL and revision `main`. A private
   repository needs a GitHub credential in the workspace.
2. Pick a compute environment and a work directory in your bucket.
3. First launch with the config profile `test` and only `outdir` set.
4. Then launch without the profile, with your own `input`, `ref_panel` and `outdir`.

## Test

`nextflow run . -profile test,docker --outdir results` uses simulated data from
`tests/make_test_data.py`.

To check only the wiring, without Docker or any of the tools (outputs are empty files):
`nextflow run . -profile test -stub --outdir results-stub`
