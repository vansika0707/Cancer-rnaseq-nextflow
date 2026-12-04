#!/usr/bin/env bash
# Check that a `-profile test` run produced the output AND the expected answer.
# Usage: bash tests/check_test_results.sh [results_dir]     (default: results_test)
#
# The test data is synthetic with a known truth (see tests/make_test_data.py):
#   E2F-target genes are higher in tumor, oxidative-phosphorylation genes are lower.

OUT="${1:-results_test}"
fail=0

ok()   { echo "  PASS  $1"; }
bad()  { echo "  FAIL  $1"; fail=1; }

echo "Checking $OUT"

# 1. Expected output files exist
for f in deseq2/deseq2_results.csv deseq2/pca.png deseq2/volcano.png deseq2/heatmap.png \
         enrichment/gsea_results.csv enrichment/gsea_dotplot.png; do
    if [ -s "$OUT/$f" ]; then ok "found $f"; else bad "missing or empty: $f"; fi
done
if ls "$OUT"/multiqc/*.html >/dev/null 2>&1; then ok "found multiqc report"; else bad "missing multiqc report"; fi

# 2. Differential expression found a clear signal (columns: GENEID,baseMean,log2FC,lfcSE,stat,pvalue,padj,SYMBOL)
RES="$OUT/deseq2/deseq2_results.csv"
if [ -s "$RES" ]; then
    n_sig=$(awk -F, 'NR>1 && $7!="NA" && $7<0.05 {n++} END{print n+0}' "$RES")
    if [ "$n_sig" -ge 50 ]; then ok "$n_sig genes significant (200 of the 300 genes were built to change)"; else bad "only $n_sig significant genes (expected 50 or more)"; fi
fi

# 3. Pathway direction matches the truth (NES is column 5; positive = higher in tumor)
GS="$OUT/enrichment/gsea_results.csv"
nes() { awk -F, -v id="$1" '{gsub(/"/,"",$1)} $1==id {print $5}' "$GS"; }
if [ -s "$GS" ]; then
    e2f=$(nes HALLMARK_E2F_TARGETS)
    ox=$(nes HALLMARK_OXIDATIVE_PHOSPHORYLATION)
    if [ -n "$e2f" ] && awk -v x="$e2f" 'BEGIN{exit !(x>0)}'; then ok "E2F targets up in tumor (NES $e2f)"; else bad "E2F targets not up in tumor (NES '$e2f')"; fi
    if [ -n "$ox" ]  && awk -v x="$ox"  'BEGIN{exit !(x<0)}'; then ok "oxidative phosphorylation down in tumor (NES $ox)"; else bad "oxidative phosphorylation not down in tumor (NES '$ox')"; fi
fi

echo
if [ "$fail" -eq 0 ]; then echo "ALL CHECKS PASSED"; else echo "SOME CHECKS FAILED"; exit 1; fi
