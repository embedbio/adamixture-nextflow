#!/usr/bin/env bash
# Give the batch's SNPs the panel's chromosome names and IDs, and list the SNPs to analyse.
#
#   harmonise_snps.sh <batch.bim> <panel.bim> <pruned_snps|""> <chrom_map.csv|""> <min_overlap> <report.tsv>
#
# SNPs are matched on chromosome, position and the two alleles (in either order), after applying
# the chromosome map (old,new) and ignoring a "chr" prefix. SNP IDs are not used for matching.
# Writes harmonised.bim (same rows as batch.bim, so it still fits the .bed) and snps.txt
# (the panel SNPs to analyse, limited to pruned_snps when given).
set -euo pipefail

batch=$1 panel=$2 pruned=$3 map=$4 min=$5 report=$6

awk -v min="$min" -v report="$report" -v has_pruned="${pruned:+1}" '
    function bare(s) { sub(/^chr/, "", s); return s }
    function key(chrom) { return chrom ":" $4 ":" ($5 < $6 ? $5 ":" $6 : $6 ":" $5) }
    { sub(/\r$/, "") }
    mode == "map"    { if (split($0, a, ",") >= 2) map[bare(a[1])] = bare(a[2]); next }
    mode == "pruned" { if (NF) want[$1]; next }
    mode == "panel"  {
        if ($2 in seen) {
            print "ERROR: panel SNP ID " $2 " is not unique" > "/dev/stderr"
            failed = 1; exit 1
        }
        seen[$2]
        # The panel already uses the new names, so the map is not applied to it
        k = key(bare($1))
        panel_name[bare($1)] = $1
        if ((has_pruned && !($2 in want)) || (k in id)) next
        id[k] = $2; n_panel++
        if (n_panel == 1) eg_panel = k
        print $2 > "snps.txt"
        next
    }
    {
        # Rename every row, matched or not: PLINK needs each chromosome in one block
        c = bare($1)
        if (c in map) c = map[c]
        k = key(c); n_batch++
        if (n_batch == 1) eg_batch = k
        $1 = (c in panel_name) ? panel_name[c] : c
        if ((k in id) && !(k in used)) { used[k]; n_shared++; $2 = id[k] }
        else $2 = "unused_" n_batch
        print > "harmonised.bim"
    }
    END {
        if (failed) exit 1
        frac = n_panel ? n_shared / n_panel : 0
        printf "batch_snps\tpanel_snps\tshared_snps\tfraction_of_panel\n%d\t%d\t%d\t%.4f\n", \
            n_batch, n_panel, n_shared, frac > report
        printf "%d of %d panel SNPs are in the batch (%.1f%%)\n", n_shared, n_panel, 100 * frac
        if (!n_panel) {
            print "ERROR: no panel SNPs to analyse; --pruned_snps must list IDs from the panel .bim" > "/dev/stderr"
            exit 1
        }
        if (!n_shared || frac < min) {
            printf "ERROR: only %.1f%% of the panel SNPs are in the batch (--min_snp_overlap %s).\n" \
                   "Check the genome build and chromosome names (--chrom_map).\n" \
                   "First batch SNP: %s   First panel SNP: %s\n", \
                   100 * frac, min, eg_batch, eg_panel > "/dev/stderr"
            exit 1
        }
    }
' OFS='\t' \
    mode=map    "${map:-/dev/null}" \
    mode=pruned "${pruned:-/dev/null}" \
    mode=panel  "$panel" \
    mode=batch  "$batch"
