#!/usr/bin/env bash

# =============================================================================
# Title       : SLEmx (lupus) — per-sample QC of the final callset [FENIX]
# Description : Reads the Step 06 VCFs (<out>/vqsr/slemx.chrN.vqsr.vcf.gz), PASS
#               sites only, and writes ONE row per sample to a TSV, so samples
#               that behave differently stand out (watch-list: the Apr 2026
#               batch, Q007, Q040). Also finds duplicate / related samples.
#
#               SLURM jobs:
#                 stats      array, one task per chromosome:
#                              bcftools stats -s - (per-sample counts), and a
#                              common-SNP genotype table (one SNP per 20 kb)
#                 aggregate  1 job after the array: sums the chromosomes,
#                              z-scores, kinship + PCA (R), writes the TSVs
#               Anything already done is skipped. A chromosome is redone if its
#               VCF is newer than its outputs (e.g. after a Step 06 re-apply).
#
#               Per-sample metrics (SNP genotypes unless said otherwise):
#                 mean_dp       FORMAT/DP, mean over the PASS sites the sample has a genotype at
#                 het_hom       het / hom-alt SNP genotypes
#                 titv          Ti/Tv of the sample's non-ref SNP genotypes
#                 missing_pct   % of PASS sites (SNP+indel) with no genotype
#                 singletons    non-ref alleles seen only in this sample
#                 nonref        het + hom-alt SNP genotypes
#                 sing_snv      singleton SNVs (one carrier in the cohort, het)
#                 pct_CA        % of them that are C>A/G>T — oxidative DNA damage
#                               (8-oxoG) adds false C>A calls; z_CA flags a sample
#                               whose share is high for its depth (NA if it has
#                               < 200 singleton SNVs: too few for a share)
#                 pct_CT        % C>T/G>A (deamination; also the main germline class)
#               Low depth changes all of these (fewer hets called, more
#               missing). So each z_* column compares the sample with its
#               DEPTH PEERS — the 12 samples closest in depth:
#                 z = (value - peers' median) / (1.4826 * peers' MAD)
#               (the MAD has a floor, so a very tight peer group does not blow
#               up z). |z| >= 3 -> flag. NOTE a low singleton count is what a
#               duplicate or a close relative in the cohort looks like: check
#               the kinship columns before calling it a sample problem.
#
#               Kinship (KING-robust, all pairs) on the genotype table
#               (MAF >= 5%, missing < 5%, one SNP per 20 kb):
#                 kinship_raw  plain KING-robust. Low depth pulls it DOWN
#                          (missed hets): a duplicate of two ~4X samples
#                          reads ~0.3, i.e. "1st degree".
#                 kinship  corrected with each sample's het-call rate
#                          (het_call_rate = called hets / hets expected from
#                          the cohort frequencies): ~0.5 same person, ~0.25
#                          1st degree (parent/child, siblings), ~0.125 2nd,
#                          ~0.06 3rd, ~0 unrelated. Degrees use this one.
#                 het_conc shared hets / shared hets expected for the same
#                          person: ~1 same person, ~0.5 1st degree.
#                 ibs0_pct opposite homozygotes (0/0 vs 1/1): ~0 for the same
#                          person and for parent/child, higher for siblings.
#               There are no identical twins in these cohorts, so a pair with
#               het_conc >= 0.8 is labelled DUPLICATE (one person, two IDs) and
#               listed first in the report; duplicate_of names them per sample.
#               het_conc separates duplicates at any depth. Degrees (1st-3rd)
#               are given only when BOTH samples call >= 60% of their hets
#               (het_call_rate); below that (~3-4X) hard calls are too noisy
#               and the pair is "low-depth" (duplicates still found). The report
#               ends with a self-check: median kinship of graded pairs ~0.
#               Confirm a pair with bin/supp/IDCHECK.gvcf_pair_concordance.sh.
#
#               PCA: the same SNPs thinned to one per 100 kb, minus long-LD
#               regions. Built on UNRELATED samples only (from each pair at 2nd
#               degree or closer, the lower-depth one is left out), then the
#               left-out ones are projected onto it (pca_set = projected).
#               Related pairs would otherwise make their own PCs. PC1-PC4 in the
#               TSV; how much of each PC the batch explains (R^2, unrelated
#               samples) in the report. In a Mexican cohort the top PCs are
#               mostly ancestry: a high batch R^2 means a batch effect OR a
#               batch recruited from a different population.
#
#               Batch = the directory above the sample dir in the frozen S04
#               map (BAMQC/Batch24/L001/chrom_gvcf -> Batch24). Override with
#               --batches FILE (sample <TAB> batch).
#
# Output      : <out>/sample_qc/slemx.sample_qc.tsv           one row per sample
#               <out>/sample_qc/slemx.sample_qc.batches.tsv   medians per batch
#               <out>/sample_qc/slemx.kinship.related.tsv     pairs >= 3rd degree
#               <out>/sample_qc/slemx.kinship.all_pairs.tsv.gz
#               <out>/sample_qc/slemx.pca.tsv, .pca.eigen.tsv, .pca.pdf
#
# Usage       : bash SLEMX.sample_qc.sh --check       # inputs, batch table; nothing submitted
#               bash SLEMX.sample_qc.sh [--dry-run]   # submit stats array + aggregate
#               bash SLEMX.sample_qc.sh --status
#               bash SLEMX.sample_qc.sh --report      # print the summary again
#               bash SLEMX.sample_qc.sh --aggregate   # (re)build the TSVs now, no SLURM
#                 --out DIR       cohort root (default /mnt/data/amedina/esalazarf/SLEmx_JVC)
#                 --batches FILE  sample <TAB> batch, instead of the S04 map dirs
# =============================================================================

set -euo pipefail

# <CONFIG> ----------------------------------------------------------------
OUTPUT_ROOT="/mnt/data/amedina/esalazarf/SLEmx_JVC"
TAG="slemx"
DATA_GROUP="amedina"
AUTOSOMES="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22"
WATCH_SAMPLES="Q007 Q040"         # flagged in the 2026-10 audit
WATCH_BATCHES="Lupus_Apr2026"     # SUS20260416035-Lupus_Apr26 (map dir .../LES_JVC/Lupus_Apr2026/<ID>)
Z_FLAG=3                          # |z vs depth peers| at or above this -> flag
DEPTH_PEERS=12                    # samples closest in depth used as the reference
SPEC_MIN_SING=200                 # fewer singleton SNVs than this: no z_CA (share too noisy)
GENO_MAF="0.05"; GENO_MAXMISS="0.05"; GENO_THIN_BP=20000   # genotype table (kinship)
PCA_THIN_BP=100000                # PCA uses one SNP per 100 kb of that table
# Long-range LD regions left out of the PCA (hg38, approximate): MHC,
# 8p23.1 inversion, 17q21.31 inversion.
PCA_EXCLUDE="chr6:25000000-34000000 chr8:8000000-12500000 chr17:45400000-46800000"
KIN_RELATED="0.0884"              # kinship >= this (2nd degree or closer): one of the pair leaves the PCA
KIN_REPORT="0.0442"               # kinship >= this (3rd degree or closer): listed in kinship.related.tsv
KIN_DUP_CONC="0.8"                # het_conc >= this -> DUPLICATE (robust at any depth; relatives stay <= ~0.6)
KIN_MIN_Q="0.6"                   # degrees only for pairs where BOTH samples call >= 60% of their hets:
                                  # below that (~3-4X) the correction is not reliable (2026-12-08: it
                                  # gave false 1st/2nd-degree pairs among the 3.4X Q samples)
R_MODULE="r/4.4.1"                # as in config.yaml remote: modules
# Measured 2026-12-08 (jobs 491853/491880, 164 samples): stats 18 s - 1:49 per
# chromosome, peak 1.9G; aggregate 9 s, 0.3G (before kinship, which holds the
# genotype table in memory: ~1-2G for 164 samples x ~130k SNPs).
STATS_MEM="3G";  STATS_HOURS=1
AGG_MEM="6G";    AGG_HOURS=1
# <\CONFIG> -----------------------------------------------------------------

SELF="$(readlink -f "$0")"
HERE="$(cd "$(dirname "$SELF")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
CONFIG_FILE="$REPO/config/config.yaml"

MODE="submit"; BATCHES_FILE=""; TASK=""
while [ $# -gt 0 ]; do
  case "$1" in
    --check)     MODE="check";  shift ;;
    --status)    MODE="status"; shift ;;
    --report)    MODE="report"; shift ;;
    --aggregate) MODE="aggregate"; shift ;;
    --dry-run)   MODE="dry";    shift ;;
    --worker)    MODE="worker"; TASK="${2:?--worker needs a task index}"; shift 2 ;;
    --out)       OUTPUT_ROOT="${2:?--out needs a directory}"; shift 2 ;;
    --batches)   BATCHES_FILE="${2:?--batches needs a file}"; shift 2 ;;
    -h|--help)   sed -n '4,90p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *)           echo "[X]  unknown argument: $1  (--help)"; exit 2 ;;
  esac
done
OUTPUT_ROOT="${OUTPUT_ROOT%/}"
VCF_DIR="$OUTPUT_ROOT/vqsr"
QC="$OUTPUT_ROOT/sample_qc"
LOG_DIR="$OUTPUT_ROOT/logs"
FROZEN_MAP="$OUTPUT_ROOT/${TAG}.sample_map.S04.tsv"
JOB_BASE="JVC-SQC-${TAG}"
N_CHROMS=$(echo "$AUTOSOMES" | wc -w | tr -d ' ')

in_vcf()   { echo "$VCF_DIR/${TAG}.$1.vqsr.vcf.gz"; }
stats_of() { echo "$QC/stats/${TAG}.$1.PASS.stats.txt"; }
geno_of()  { echo "$QC/geno/${TAG}.$1.geno.txt.gz"; }
spec_of()  { echo "$QC/spectrum/${TAG}.$1.singletons.tsv"; }
vcf_done() { [[ -s "$1" && -s "$1.tbi" ]]; }
newer()    { [[ -s "$1" && "$1" -nt "$2" ]]; }     # $1 exists and is newer than $2
# Done = both outputs exist and are newer than the VCF they came from.
chrom_done() { local v; v="$(in_vcf "$1")"; newer "$(stats_of "$1")" "$v" && newer "$(geno_of "$1")" "$v" && newer "$(spec_of "$1")" "$v"; }
chrom_at() { echo "$AUTOSOMES" | tr ' ' '\n' | sed -n "${1}p"; }
now()      { echo "${EPOCHSECONDS:-$(date +%s)}"; }
OUT_TSV="$QC/${TAG}.sample_qc.tsv"
BATCH_TSV="$QC/${TAG}.sample_qc.batches.tsv"
SB_TSV="$QC/${TAG}.sample_batches.tsv"
KIN_REL_TSV="$QC/${TAG}.kinship.related.tsv"
KIN_ALL_TSV="$QC/${TAG}.kinship.all_pairs.tsv.gz"
KP_INFO="$QC/${TAG}.kin_pca.info"

load_bcftools() {
  if ! command -v bcftools >/dev/null && command -v module >/dev/null 2>&1; then module load bcftools >/dev/null 2>&1 || true; fi
  command -v bcftools >/dev/null || { echo "[X]  bcftools not found (module load bcftools)"; exit 1; }
}
load_r() {   # returns 1 if Rscript is still missing
  if ! command -v Rscript >/dev/null && command -v module >/dev/null 2>&1; then module load "$R_MODULE" >/dev/null 2>&1 || true; fi
  command -v Rscript >/dev/null
}

# --- sample -> batch table: sample  batch  watch  source  map_label -------------
# From --batches FILE, else from the frozen S04 map (label <TAB> .../<batch>/<ID>/chrom_gvcf).
# VCF sample names come from the GVCF headers; a label that differs from its
# header name is matched by reading that sample's chr22 GVCF header.
build_sample_batches() {   # $1 = file with the VCF sample names, one per line
  local names="$1" tmp src
  tmp="$(mktemp "${TMPDIR:-/tmp}/sqc_map.XXXXXX")"
  if [[ -n "$BATCHES_FILE" ]]; then
    [[ -s "$BATCHES_FILE" ]] || { echo "[X]  --batches file not found or empty: $BATCHES_FILE"; exit 1; }
    awk -F'\t' '!/^[[:space:]]*(#|$)/ {print $1 "\t" $2 "\t" $1}' "$BATCHES_FILE" > "$tmp"; src="$BATCHES_FILE"
  else
    [[ -s "$FROZEN_MAP" ]] || { echo "[X]  frozen S04 map not found: $FROZEN_MAP  (or pass --batches FILE)"; exit 1; }
    # label <TAB> batch <TAB> header name (= label unless the GVCF header says otherwise)
    while IFS=$'\t' read -r label dir _r || [[ -n "${label:-}" ]]; do
      label="${label%$'\r'}"; dir="${dir%$'\r'}"; dir="${dir%/}"
      [[ -z "${label// }" || "$label" == \#* ]] && continue
      [[ "$(basename "$dir")" == chrom_gvcf ]] && dir="$(dirname "$dir")"
      b="$(basename "$(dirname "$dir")")"
      h="$label"
      if ! grep -qxF "$label" "$names"; then
        g="$(ls "$dir"/chrom_gvcf/*.chr22.g.vcf.gz 2>/dev/null | head -1 || true)"
        [[ -n "$g" ]] && h="$(bcftools query -l "$g" 2>/dev/null | head -1)"
      fi
      printf '%s\t%s\t%s\n' "$label" "$b" "${h:-$label}"
    done < "$FROZEN_MAP" > "$tmp"
    src="$FROZEN_MAP"
  fi
  # Watch samples match the VCF name OR the map label, ignoring "_" (Q_040 = Q040).
  awk -F'\t' -v OFS='\t' -v ws="$WATCH_SAMPLES" -v wb=" $WATCH_BATCHES " -v src="$src" '
    function nz(x) { gsub(/_/, "", x); return x }
    BEGIN { n = split(ws, a, " "); for (i = 1; i <= n; i++) WS[nz(a[i])] = 1 }
    NR==FNR { B[$3]=$2; L[$3]=$1; next }
    { b = ($1 in B) ? B[$1] : "?"; l = ($1 in L) ? L[$1] : $1
      w = ((nz($1) in WS) || (nz(l) in WS)) ? "sample" : (index(wb, " " b " ") ? "batch" : "-")
      print $1, b, w, src, l }' "$tmp" "$names"
  rm -f "$tmp"
}

# --- worker: one chromosome (runs inside the SLURM array) ----------------------
if [[ "$MODE" == worker ]]; then
  load_bcftools
  c="$(chrom_at "$TASK")"; [[ -n "$c" ]] || { echo "<ERROR> no chromosome for task $TASK"; exit 1; }
  v="$(in_vcf "$c")"; s="$(stats_of "$c")"; g="$(geno_of "$c")"; sp="$(spec_of "$c")"
  vcf_done "$v" || { echo "<ERROR> missing VCF or index: $v"; exit 1; }
  mkdir -p "$(dirname "$s")" "$(dirname "$g")" "$(dirname "$sp")"
  t0=$(now)
  echo "<START> $c  $v   (node $(hostname))"
  # Three passes over the VCF, at the same time; each skipped if up to date.
  p1=""; p2=""; p3=""
  if newer "$s" "$v"; then echo "[SKIP] stats up to date: $s"
  else
    ( set -o pipefail
      bcftools stats -f PASS -s - "$v" > "$s.tmp" && mv -f "$s.tmp" "$s" ) &
    p1=$!
  fi
  if newer "$g" "$v"; then echo "[SKIP] genotype table up to date: $g"
  else
    ( set -o pipefail
      bcftools view -f PASS -m2 -M2 -v snps -i "MAF>=$GENO_MAF && F_MISSING<$GENO_MAXMISS" -Ou "$v" \
      | bcftools query -f '%CHROM\t%POS[\t%GT]\n' \
      | awk -F'\t' -v w="$GENO_THIN_BP" '
          BEGIN { last = -1 }
          { win = int($2 / w); if (win == last) next; last = win
            s = ""
            for (i = 3; i <= NF; i++) {          # dosage of ALT: 0/1/2, 9 = missing
              gt = $i
              if (gt ~ /\./) d = 9; else d = (substr(gt,1,1) == "1") + (substr(gt,3,1) == "1")
              s = s d }
            print $1 "\t" $2 "\t" s }' \
      | gzip -c > "$g.tmp" && mv -f "$g.tmp" "$g" ) &
    p2=$!
  fi
  # Singleton spectrum: SNVs where exactly one sample carries ALT, as a het.
  # Counted per sample in 6 classes (strand-collapsed): CA = C>A/G>T (oxidative
  # damage, 8-oxoG), CT = C>T/G>A (deamination; also the main germline class), ...
  if newer "$sp" "$v"; then echo "[SKIP] singleton spectrum up to date: $sp"
  else
    ( set -o pipefail
      bcftools view -f PASS -m2 -M2 -v snps -i 'MAC==1' -Ou "$v" \
      | bcftools query -f '%REF\t%ALT[\t%GT]\n' \
      | awk -F'\t' -v OFS='\t' -v names="$(bcftools query -l "$v" | paste -sd' ' -)" '
          BEGIN { split(names, NM, " ")
                  split("C>A G>T C>G G>C C>T G>A T>A A>T T>C A>G T>G A>C", x, " ")
                  split("CA CA CG CG CT CT TA TA TC TC TG TG", y, " "); for (i = 1; i <= 12; i++) CL[x[i]] = y[i] }
          { nc = 0
            for (i = 3; i <= NF; i++) if (index($i, "1")) { nc++; who = i; if (nc > 1) next }
            if (nc != 1 || $who !~ /^(0[\/|]1|1[\/|]0)$/ || !(($1 ">" $2) in CL)) next
            n[NM[who - 2] "\t" CL[$1 ">" $2]]++ }
          END { for (k in n) print k, n[k] }' > "$sp.tmp" && mv -f "$sp.tmp" "$sp" ) &
    p3=$!
  fi
  rc=0
  [[ -z "$p1" ]] || wait "$p1" || rc=1
  [[ -z "$p2" ]] || wait "$p2" || rc=$((rc + 2))
  [[ -z "$p3" ]] || wait "$p3" || rc=$((rc + 4))
  if (( rc )); then rm -f "$s.tmp" "$g.tmp" "$sp.tmp"; echo "<ERROR> $c failed (code $rc = sum of 1 stats, 2 genotype table, 4 singleton spectrum)"; exit 1; fi
  echo "[i]  PSC rows: $(grep -c '^PSC' "$s")   genotype-table SNPs: $(gzip -dc "$g" | wc -l | tr -d ' ')   singleton SNVs: $(awk -F'\t' '{n+=$3} END {print n+0}' "$sp")"
  echo "<SUCCESS> $c  [$(( ($(now) - t0) / 60 )) min]"
  echo "[DONE] $s"
  exit 0
fi

# --- summary printer (aggregate + report) --------------------------------------
info() { awk -F= -v k="$1" '$1==k {print $2}' "$KP_INFO" 2>/dev/null; }
print_summary() {
  [[ -s "$OUT_TSV" ]] || { echo "[X]  no table yet: $OUT_TSV"; exit 1; }
  echo
  echo "[i]  $(($(wc -l < "$OUT_TSV") - 1)) samples   ->  $OUT_TSV"
  echo "[i]  z = vs the $DEPTH_PEERS samples closest in depth; flag at |z| >= $Z_FLAG"
  echo
  echo "[i]  Per batch (medians)  ->  $BATCH_TSV"
  column -t -s $'\t' "$BATCH_TSV" | sed 's/^/     /'
  echo "[i]  pct_CA = C>A/G>T share of each sample's singleton SNVs: DNA damage (oxidation) raises it."
  echo
  awk -F'\t' -v OFS='\t' '
    NR==1 { for (i=1;i<=NF;i++) c[$i]=i
            print "sample","batch","watch","mean_dp","het_hom","titv","missing_pct","singletons","flags","closest_relative"; next }
    $c["n_flags"] > 0 || $c["watch"] != "-" {
            rel = ("closest_relative" in c && $c["n_relatives"] > 0) ? $c["closest_relative"] " (" $c["max_kinship"] ")" : ""
            print $c["sample"], $c["batch"], $c["watch"], $c["mean_dp"], $c["het_hom"], $c["titv"],
                  $c["missing_pct"], $c["singletons"], ($c["flags"] == "-" ? "" : $c["flags"]), rel }' "$OUT_TSV" \
    > "$QC/.summary.tmp"
  local nf; nf=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; next} $c["n_flags"]>0{n++} END{print n+0}' "$OUT_TSV")
  echo "[i]  Flagged samples: $nf   (plus every watch-list sample, flagged or not)"
  { head -1 "$QC/.summary.tmp"; tail -n +2 "$QC/.summary.tmp" | sort -t$'\t' -k3,3r -k1,1; } \
    | column -t -s $'\t' | sed 's/^/     /'
  rm -f "$QC/.summary.tmp"
  if [[ -s "$KIN_REL_TSV" ]]; then
    local cols='NR==1 {for (i=1;i<=NF;i++) c[$i]=i; print "a","b","batch_a","batch_b","dp_a","dp_b","kinship","raw","het_conc","ibs0_pct","degree"; next}'
    local row='{print $c["a"],$c["b"],$c["batch_a"],$c["batch_b"],$c["dp_a"],$c["dp_b"],$c["kinship"],$c["kinship_raw"],$c["het_conc"],$c["ibs0_pct"],$c["degree"]}'
    local nd; nd=$(awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next} $c["degree"]=="DUPLICATE" {n++} END {print n+0}' "$KIN_REL_TSV")
    echo
    if (( nd > 0 )); then
      echo "[!]  DUPLICATES: $nd pair(s) — the same person under two IDs (no identical twins in this cohort)."
      echo "     Keep one of each pair (usually the deeper one) for analysis:"
      awk -F'\t' -v OFS='\t' "$cols"' $c["degree"]=="DUPLICATE" '"$row" "$KIN_REL_TSV" | column -t -s $'\t' | sed 's/^/     /'
      echo
    fi
    echo "[i]  Kinship (KING-robust, $(info n_kin_snps) SNPs, corrected for missed hets): pairs at 3rd degree or closer  ->  $KIN_REL_TSV"
    awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next} {n[$c["degree"]]++} END {printf "     "; for (d in n) printf "%s: %d   ", d, n[d]; print ""}' "$KIN_REL_TSV"
    awk -F'\t' -v OFS='\t' "$cols"' $c["degree"]!="DUPLICATE" '"$row" "$KIN_REL_TSV" \
      | awk 'NR <= 61' | column -t -s $'\t' | sed 's/^/     /'
    (( $(wc -l < "$KIN_REL_TSV") - nd > 61 )) && echo "     ... (first 60 shown)"
    echo "[i]  kinship = corrected for each sample's missed hets (raw = plain KING-robust, lower at low depth)."
    echo "     ~0.5 same person, ~0.25 1st degree, ~0.125 2nd, ~0.06 3rd. het_conc ~1 same person, ~0.5 1st degree."
    echo "     ibs0 ~0 for parent/child (and duplicates); > 0 for siblings. Confirm duplicates with IDCHECK."
  elif [[ -s "$KP_INFO" ]]; then
    echo; echo "[i]  Kinship ($(info n_kin_snps) SNPs): no pair at 3rd degree or closer."
  fi
  if [[ -s "$KP_INFO" ]]; then
    echo "[i]  Kinship self-check:"
    echo "     graded pairs (both samples call >= ${KIN_MIN_Q} of hets): $(info n_pairs_graded), median kinship $(info med_kin_graded)  (should be ~0)"
    echo "     low-depth pairs (not graded, duplicates only)       : $(info n_pairs_lowdepth), median kinship $(info med_kin_lowdepth)"
    echo "     $(info n_lowq_samples) sample(s) call < ${KIN_MIN_Q} of their hets: their relatives cannot be graded from hard calls."
    echo "     pairs with het_conc 0.6-${KIN_DUP_CONC} (between relatives and duplicates): $(info n_conc_gap)  (should be ~0)"
  fi
  if [[ -s "$QC/${TAG}.pca.eigen.tsv" ]]; then
    echo
    echo "[i]  PCA ($(info n_pca_snps) SNPs) on $(info n_unrelated) unrelated samples, $(info n_projected) projected  ->  $QC/${TAG}.pca.pdf"
    awk 'NR <= 7' "$QC/${TAG}.pca.eigen.tsv" | column -t -s $'\t' | sed 's/^/     /'
    echo "[i]  R^2 = share of the PC explained by batch (unrelated samples). > ~0.2 on a top PC:"
    echo "     look at the plot — batch effect or a different population."
  else
    echo; echo "[!]  no kinship/PCA (R not available, or it failed — see the aggregate log)"
  fi
}

# --- aggregate -----------------------------------------------------------------
if [[ "$MODE" == aggregate ]]; then
  load_bcftools
  miss=""; for c in $AUTOSOMES; do chrom_done "$c" || miss="$miss $c"; done
  [[ -z "$miss" ]] || { echo "[X]  stats/genotype table/singleton spectrum missing or older than the VCF for:$miss  — submit first"; exit 1; }
  mkdir -p "$QC"
  echo "[&]  ${TAG} per-sample QC — aggregate   ($(date))"
  bcftools query -l "$(in_vcf chr22)" > "$QC/.vcf_samples.txt"
  build_sample_batches "$QC/.vcf_samples.txt" > "$SB_TSV"
  nq=$(awk -F'\t' '$2=="?"' "$SB_TSV" | wc -l | tr -d ' ')
  (( nq == 0 )) || echo "[!]  $nq sample(s) with no batch (not in the map): $(awk -F'\t' '$2=="?" {printf "%s ", $1}' "$SB_TSV")"

  # 1) Sum the chromosomes: SN records, PSC (SNP genotypes) and PSI (indel genotypes).
  # bcftools gives mean depth per chromosome over CALLED sites: weight it by them (records - missing).
  # (it prints one decimal, so the genome-wide value is good to about +-0.05X.)
  for c in $AUTOSOMES; do
    awk -F'\t' -v OFS='\t' '$1=="SN" && $3=="number of records:" {n=$4} $1=="PSC" {print "PSC", $3, n, $4, $5, $6, $7, $8, $9, $10, $11, $14}
                            $1=="PSI" {print "PSI", $3, $8+$9, $10+$11}' "$(stats_of "$c")"
  done | awk -F'\t' -v OFS='\t' '
    $1=="PSC" { s=$2; if (!(s in seen)) { seen[s]=1; order[++k]=s }
                n[s]+=$3; rr[s]+=$4; ha[s]+=$5; he[s]+=$6; ts[s]+=$7; tv[s]+=$8; ind[s]+=$9
                dpw[s]+=$10*($3-$12); dpn[s]+=$3-$12; sg[s]+=$11; ms[s]+=$12; next }
    $1=="PSI" { ih[$2]+=$3; ia[$2]+=$4 }
    END { for (i=1;i<=k;i++) { s=order[i]
            print s, n[s], rr[s], ha[s], he[s], ts[s], tv[s], ind[s], (dpn[s] ? dpw[s]/dpn[s] : 0), sg[s], ms[s], ih[s]+0, ia[s]+0 } }
  ' > "$QC/.sums.tsv"
  ns=$(wc -l < "$QC/.sums.tsv" | tr -d ' ')
  for c in $AUTOSOMES; do cat "$(spec_of "$c")"; done | awk -F'\t' -v OFS='\t' '
    { n[$1, $2] += $3; t[$1] += $3 }
    END { for (k in t) print k, t[k], n[k,"CA"]+0, n[k,"CG"]+0, n[k,"CT"]+0, n[k,"TA"]+0, n[k,"TC"]+0, n[k,"TG"]+0 }' > "$QC/.spec.tsv"
  echo "[i]  summed $N_CHROMS chromosomes, $ns samples"

  # 2) Metrics + z vs depth peers (the DEPTH_PEERS samples closest in log2 depth).
  #    z = (x - peers' median) / scale, scale = 1.4826 * peers' MAD, floored at a
  #    quarter of the median of all samples' scales (so a tight group does not
  #    give huge z for tiny differences).
  awk -F'\t' -v OFS='\t' -v zf="$Z_FLAG" -v KP="$DEPTH_PEERS" -v smin="$SPEC_MIN_SING" '
    function med(a, m,   b, i, j, t) { for (i=1;i<=m;i++) b[i]=a[i]
      for (i=2;i<=m;i++) { t=b[i]; for (j=i-1; j>=1 && b[j]>t; j--) b[j+1]=b[j]; b[j+1]=t }
      return (m % 2) ? b[(m+1)/2] : (b[m/2] + b[m/2+1]) / 2 }
    function peerz(k,   i, j, t, kp, bj, bd, dd, used, v, ad, md, tmp, fl, sc) {
      kp = (KP < N-1) ? KP : N-1
      for (i=1;i<=N;i++) {
        split("", used)
        for (t=1;t<=kp;t++) { bj=0
          for (j=1;j<=N;j++) if (j!=i && !(j in used)) { dd = X[j]-X[i]; if (dd<0) dd=-dd; if (!bj || dd<bd) { bj=j; bd=dd } }
          used[bj]=1; v[t]=M[k,bj] }
        md = med(v, kp); for (t=1;t<=kp;t++) ad[t] = (v[t]>md) ? v[t]-md : md-v[t]
        LM[i]=md; LS[i]=1.4826*med(ad, kp) }
      for (i=1;i<=N;i++) tmp[i]=LS[i]; fl = 0.25*med(tmp, N)
      for (i=1;i<=N;i++) { sc = (LS[i] > fl) ? LS[i] : fl; Z[k,i] = sc ? (M[k,i]-LM[i])/sc : 0 } }
    FNR==1 { fi++ }
    fi==1 { B[$1]=$2; W[$1]=$3; next }
    fi==2 { SPT[$1]=$2; SCA[$1]=$3; SCT[$1]=$5; next }
    { N++; S[N]=$1; nrec=$2; ha=$4; he=$5; ts=$6; tv=$7; dp=$9; sg=$10; ms=$11
      DP[N]=dp; HE[N]=he; HA[N]=ha; IH[N]=$12; IA[N]=$13; SG[N]=sg
      HH[N]=ha ? he/ha : 0; TT[N]=tv ? ts/tv : 0; MP[N]=nrec ? 100*ms/nrec : 0; NR_[N]=he+ha
      X[N] = (dp > 0) ? log(dp)/log(2) : 0
      ST[N]=SPT[$1]+0; PCA_[N]=ST[N] ? 100*SCA[$1]/ST[N] : 0; PCT_[N]=ST[N] ? 100*SCT[$1]/ST[N] : 0
      M[1,N]=HH[N]; M[2,N]=TT[N]; M[3,N]=MP[N]; M[4,N]=log(sg+1)/log(10); M[5,N]=NR_[N]; M[6,N]=PCA_[N] }
    END {
      split("het_hom titv missing singletons nonref CA", K, " ")
      for (k=1;k<=6;k++) peerz(k)
      print "sample","batch","watch","mean_dp","nonref","het","hom_alt","het_hom","titv","missing_pct", \
            "singletons","indel_het","indel_hom","sing_snv","pct_CA","pct_CT", \
            "z_het_hom","z_titv","z_missing","z_singletons","z_nonref","z_CA","n_flags","flags"
      for (i=1;i<=N;i++) {
        f=""; nf=0
        if (ST[i] < smin) Z[6,i] = 0                    # too few singletons for a C>A share
        for (k=1;k<=6;k++) if (Z[k,i] >= zf || Z[k,i] <= -zf) { nf++; f = f (f?";":"") sprintf("%s:%+.1f", K[k], Z[k,i]) }
        print S[i], (S[i] in B ? B[S[i]] : "?"), (S[i] in W ? W[S[i]] : "-"), sprintf("%.2f", DP[i]), NR_[i], HE[i], HA[i],
              sprintf("%.3f", HH[i]), sprintf("%.3f", TT[i]), sprintf("%.3f", MP[i]), SG[i], IH[i], IA[i],
              ST[i], sprintf("%.2f", PCA_[i]), sprintf("%.2f", PCT_[i]),
              sprintf("%.2f", Z[1,i]), sprintf("%.2f", Z[2,i]), sprintf("%.2f", Z[3,i]), sprintf("%.2f", Z[4,i]), sprintf("%.2f", Z[5,i]), (ST[i] < smin ? "NA" : sprintf("%.2f", Z[6,i])),
              nf, (f ? f : "-") } }
  ' "$SB_TSV" "$QC/.spec.tsv" "$QC/.sums.tsv" > "$OUT_TSV.tmp"

  # 3) Kinship + PCA (R, base only). Adds kinship + PC columns when it works.
  rm -f "$KIN_REL_TSV" "$KIN_ALL_TSV" "$KP_INFO" "$QC/${TAG}.pca.tsv" "$QC/${TAG}.pca.eigen.tsv" "$QC/${TAG}.pca.nsnps"
  kp_ok=false
  if load_r; then
    cat > "$QC/.kin_pca.R" <<'REOF'
args <- commandArgs(TRUE); qc <- args[1]; tag <- args[2]; chroms <- strsplit(args[3], " ")[[1]]; qtab <- args[4]
thin  <- as.numeric(Sys.getenv("SQC_PCA_THIN")); excl <- strsplit(Sys.getenv("SQC_PCA_EXCL"), " ")[[1]]
k_rel <- as.numeric(Sys.getenv("SQC_KIN_REL")); k_rep <- as.numeric(Sys.getenv("SQC_KIN_REP"))
k_dup <- as.numeric(Sys.getenv("SQC_KIN_DUP")); k_minq <- as.numeric(Sys.getenv("SQC_KIN_MINQ"))
out <- function(x) file.path(qc, paste0(tag, x))
smp <- readLines(file.path(qc, ".vcf_samples.txt")); N <- length(smp)
sb  <- read.delim(file.path(qc, paste0(tag, ".sample_batches.tsv")), header = FALSE, colClasses = "character")
batch <- sb$V2[match(smp, sb$V1)]; batch[is.na(batch)] <- "?"
watch <- sb$V3[match(smp, sb$V1)] %in% "sample"
qt <- read.delim(qtab, colClasses = c(sample = "character")); dp <- qt$mean_dp[match(smp, qt$sample)]

# genotype table: chrom, pos, one char per sample (0/1/2 ALT dosage, 9 = missing)
chr <- character(0); pos <- numeric(0); rows <- character(0)
for (c in chroms) {
  L <- readLines(gzfile(file.path(qc, "geno", paste0(tag, ".", c, ".geno.txt.gz"))))
  if (!length(L)) next
  p <- strsplit(L, "\t", fixed = TRUE)
  chr <- c(chr, vapply(p, `[`, "", 1)); pos <- c(pos, as.numeric(vapply(p, `[`, "", 2))); rows <- c(rows, vapply(p, `[`, "", 3))
}
stopifnot(length(rows) > 0, all(nchar(rows) == N))
G <- matrix(unlist(lapply(rows, utf8ToInt), use.names = FALSE) - 48L, ncol = N, byrow = TRUE)
rm(rows); G[G == 9L] <- NA_integer_

# --- KING-robust kinship, all pairs ---
M  <- !is.na(G); G0 <- G; G0[!M] <- -1L
H  <- (G0 == 1L) * 1; Mm <- M * 1; A0 <- (G0 == 0L) * 1; A2 <- (G0 == 2L) * 1
HH <- crossprod(H)                                   # both het
HM <- crossprod(H, Mm)                               # [i,j]: i het, j called
I0 <- crossprod(A0, A2); I0 <- I0 + t(I0)            # opposite homozygotes (0/0 vs 1/1)
SH <- crossprod(A0 + A2, H)                          # [i,j]: i homozygous, j het
NB <- crossprod(Mm)                                  # both called
# Het-call rate q: observed hets / hets expected from the cohort allele
# frequencies at the sample's called sites. At low depth a het whose reads all
# show one allele is called 0/0 or 1/1 (q < 1). That lowers shared hets AND
# adds false opposite homozygotes, so raw kinship is pulled down hard (two
# unrelated ~4X samples read ~ -0.5, a duplicate pair ~0.3).
pa <- rowMeans(G, na.rm = TRUE) / 2; pa[!is.finite(pa)] <- 0
q  <- pmin(1, colSums(H) / colSums(Mm * (2 * pa * (1 - pa))))
rm(G0, H, Mm, M, A0, A2)
Qr <- matrix(q, N, N); Qc <- t(Qr)                   # Qr[i,j] = q_i, Qc[i,j] = q_j
kin  <- (HH - 2 * I0) / (HM + t(HM))                 # raw KING-robust
# Correction: a true het is seen as het (q), 0/0 ((1-q)/2) or 1/1 ((1-q)/2);
# homozygotes are seen as they are. Inverting that per sample on the 3x3 table
# of genotype pairs gives the true counts:
#   shared hets  HH / (q_i q_j);  hets of i  HM / q_i;
#   opposite homs I0 - c_i (i het, j hom) - c_j (i hom, j het) + 2 c_i c_j HH,
#   with c = (1 - q) / (2 q).
Cr <- (1 - Qr) / (2 * Qr); Cc <- (1 - Qc) / (2 * Qc)
I0c  <- I0 - Cr * t(SH) - Cc * SH + 2 * Cr * Cc * HH
kadj <- (HH / (Qr * Qc) - 2 * I0c) / (HM / Qr + t(HM) / Qc)
# het_conc: shared hets / shared hets expected if they were the same person
# (~1 duplicate, ~0.5 parent/child or siblings, ~0.4 unrelated).
conc <- 2 * HH / (HM * Qc + t(HM) * Qr)
diag(kin) <- NA; diag(kadj) <- NA; diag(conc) <- NA
# No identical twins in these cohorts: a duplicate = one person under two IDs.
# Duplicates by het_conc, which holds at any depth. Degrees (from the
# corrected kinship) only where both samples call >= k_minq of their hets:
# at ~3-4X the correction amplifies genotype errors 2-3x and is not reliable.
Dm  <- !is.na(conc) & conc >= k_dup
OKq <- outer(q >= k_minq, q >= k_minq, "&")
degree <- function(k, dupl, okq) ifelse(dupl, "DUPLICATE", ifelse(!okq, "low-depth",
            ifelse(k >= 0.354, "check", ifelse(k >= 0.177, "1st", ifelse(k >= 0.0884, "2nd", ifelse(k >= 0.0442, "3rd", "unrel"))))))
ut <- which(upper.tri(kin), arr.ind = TRUE)
pairs <- data.frame(a = smp[ut[, 1]], b = smp[ut[, 2]], batch_a = batch[ut[, 1]], batch_b = batch[ut[, 2]],
                    dp_a = dp[ut[, 1]], dp_b = dp[ut[, 2]], q_a = round(q[ut[, 1]], 3), q_b = round(q[ut[, 2]], 3),
                    n_snps = NB[ut], hethet = HH[ut], ibs0 = I0[ut], ibs0_raw_pct = round(100 * I0[ut] / NB[ut], 3),
                    ibs0_pct = round(100 * I0c[ut] / NB[ut], 3), het_conc = round(conc[ut], 3),
                    kinship_raw = round(kin[ut], 4), kinship = round(kadj[ut], 4), stringsAsFactors = FALSE)
pairs$degree <- degree(pairs$kinship, Dm[ut], OKq[ut])
kin <- kadj
pairs <- pairs[order(-pairs$kinship), ]
gz <- gzfile(out(".kinship.all_pairs.tsv.gz"), "w"); write.table(pairs, gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
rk <- c(DUPLICATE = 1, check = 2, "1st" = 3, "2nd" = 4, "3rd" = 5)
rel <- pairs[pairs$degree %in% names(rk), ]; rel <- rel[order(rk[rel$degree], -rel$kinship), ]
write.table(rel, out(".kinship.related.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# Self-check: median corrected kinship should be ~0 (most pairs are unrelated);
# het_conc between 0.6 and k_dup should be (nearly) empty.
uo <- OKq[ut]
cal <- c(paste0("n_pairs_graded=", sum(uo)), paste0("n_pairs_lowdepth=", sum(!uo)),
         paste0("med_kin_graded=", if (any(uo)) round(median(kadj[ut][uo], na.rm = TRUE), 4) else "NA"),
         paste0("med_kin_lowdepth=", if (any(!uo)) round(median(kadj[ut][!uo], na.rm = TRUE), 4) else "NA"),
         paste0("n_conc_gap=", sum(conc[ut] >= 0.6 & conc[ut] < k_dup, na.rm = TRUE)),
         paste0("n_lowq_samples=", sum(q < k_minq)))

# --- unrelated set: drop, one at a time, the sample with the most 2nd-degree-or-closer
#     partners still in the set (ties: the lower-depth one) ---
R <- Dm | (OKq & !is.na(kin) & kin >= k_rel)        # duplicates + graded 2nd degree or closer
keep <- rep(TRUE, N)
repeat {
  idx <- which(keep); cnt <- rowSums(R[idx, idx, drop = FALSE])
  if (!any(cnt > 0)) break
  cand <- idx[cnt == max(cnt)]; keep[cand[order(dp[cand])][1]] <- FALSE
}

# --- PCA on the unrelated set, others projected ---
inx <- rep(FALSE, length(pos))
for (e in excl) { x <- strsplit(e, "[:-]")[[1]]; inx <- inx | (chr == x[1] & pos >= as.numeric(x[2]) & pos <= as.numeric(x[3])) }
sel <- !inx; key <- paste(chr, floor(pos / thin)); sel[sel] <- !duplicated(key[sel])
Gp <- G[sel, , drop = FALSE]; rm(G)
p  <- rowMeans(Gp[, keep, drop = FALSE], na.rm = TRUE) / 2
ok <- is.finite(p) & p > 0 & p < 1; Gp <- Gp[ok, , drop = FALSE]; p <- p[ok]
Z  <- (Gp - 2 * p) / sqrt(2 * p * (1 - p)); Z[is.na(Z)] <- 0        # missing -> mean
X  <- t(Z) / sqrt(nrow(Z)); rm(Z, Gp)
nk <- min(10, sum(keep) - 1)
sv <- svd(X[keep, , drop = FALSE], nu = 0, nv = nk)
pcs <- X %*% sv$v; colnames(pcs) <- paste0("PC", 1:nk)
ve  <- 100 * sv$d^2 / sum(sv$d^2)
r2  <- sapply(1:nk, function(k) if (length(unique(batch[keep])) > 1) summary(lm(pcs[keep, k] ~ factor(batch[keep])))$r.squared else NA)
pset <- ifelse(keep, "unrelated", "projected")
write.table(data.frame(sample = smp, batch = batch, pca_set = pset, round(pcs, 5)), out(".pca.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(PC = paste0("PC", 1:nk), pct_var = round(ve[1:nk], 2), R2_batch = round(r2, 3)),
            out(".pca.eigen.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# --- per-sample columns for the main table ---
kz <- kin; kz[is.na(kz) | !(OKq | Dm)] <- -Inf       # closest relative among pairs that can be graded
best <- apply(kz, 1, which.max); has <- is.finite(kz[cbind(1:N, best)])
dup_of <- vapply(1:N, function(i) if (any(Dm[i, ])) paste(smp[Dm[i, ]], collapse = ",") else "-", "")
jn <- data.frame(sample = smp, het_call_rate = round(q, 3), duplicate_of = dup_of, n_relatives = rowSums(R),
                 max_kinship = ifelse(has, round(kz[cbind(1:N, best)], 4), NA),
                 closest_relative = ifelse(has, smp[best], "-"), pca_set = pset,
                 round(pcs[, 1:min(4, nk), drop = FALSE], 5))
write.table(jn, file.path(qc, ".kin_pca.join.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(paste0("n_kin_snps=", length(pos)), paste0("n_pca_snps=", length(p)),
             paste0("n_unrelated=", sum(keep)), paste0("n_projected=", sum(!keep)), cal), out(".kin_pca.info"))

# --- plot: filled = unrelated (PCA built on them), open + name = projected ---
b <- factor(batch); pal <- rainbow(nlevels(b), v = 0.8); cols <- pal[b]
pdf(out(".pca.pdf"), width = 13, height = 5)
layout(matrix(1:3, 1), widths = c(2, 2, 1)); par(mar = c(4, 4, 2, 1))
for (pr in list(c(1, 2), c(3, 4))) {
  if (max(pr) > nk) break
  plot(pcs[, pr[1]], pcs[, pr[2]], col = cols, pch = ifelse(keep, 19, 1), cex = 0.8,
       xlab = sprintf("PC%d (%.1f%%)", pr[1], ve[pr[1]]), ylab = sprintf("PC%d (%.1f%%)", pr[2], ve[pr[2]]))
  lab <- watch | !keep
  if (any(lab)) text(pcs[lab, pr[1]], pcs[lab, pr[2]], smp[lab], pos = 3, cex = 0.5, col = ifelse(watch[lab], "black", "grey40"))
}
par(mar = c(0, 0, 0, 0)); plot.new()
legend("center", legend = c(levels(b), "", "unrelated (PCA)", "projected relative"),
       col = c(pal, NA, "black", "black"), pch = c(rep(19, nlevels(b)), NA, 19, 1), cex = 0.85, title = "batch")
invisible(dev.off())
REOF
    if SQC_PCA_THIN="$PCA_THIN_BP" SQC_PCA_EXCL="$PCA_EXCLUDE" SQC_KIN_REL="$KIN_RELATED" SQC_KIN_REP="$KIN_REPORT" \
       SQC_KIN_DUP="$KIN_DUP_CONC" SQC_KIN_MINQ="$KIN_MIN_Q" \
       Rscript "$QC/.kin_pca.R" "$QC" "$TAG" "$AUTOSOMES" "$OUT_TSV.tmp"; then kp_ok=true
    else echo "[!]  kinship/PCA failed (R error above) — the table is written without those columns"; fi
  else
    echo "[!]  Rscript not found (module load $R_MODULE) — the table is written without kinship/PCA"
  fi
  if $kp_ok; then
    awk -F'\t' -v OFS='\t' 'NR==FNR { k=$1; sub(/^[^\t]*\t/, ""); if (FNR==1) H=$0; else J[k]=$0; nf=NF; next }
                            FNR==1 { print $0, H; next }
                            { if ($1 in J) print $0, J[$1]; else { s=$0; for (i=1;i<=nf;i++) s=s OFS "NA"; print s } }' \
        "$QC/.kin_pca.join.tsv" "$OUT_TSV.tmp" > "$OUT_TSV.tmp2" && mv -f "$OUT_TSV.tmp2" "$OUT_TSV.tmp"
  else
    rm -f "$KIN_REL_TSV" "$KIN_ALL_TSV" "$KP_INFO" "$QC/${TAG}.pca.tsv" "$QC/${TAG}.pca.eigen.tsv"
  fi
  rm -f "$QC/.kin_pca.join.tsv"
  mv -f "$OUT_TSV.tmp" "$OUT_TSV"

  # 4) Per-batch medians.
  awk -F'\t' -v OFS='\t' '
    function med(a, m,   b, i, j, t) { for (i=1;i<=m;i++) b[i]=a[i]
      for (i=2;i<=m;i++) { t=b[i]; for (j=i-1; j>=1 && b[j]>t; j--) b[j+1]=b[j]; b[j+1]=t }
      return (m % 2) ? b[(m+1)/2] : (b[m/2] + b[m/2+1]) / 2 }
    NR==1 { for (i=1;i<=NF;i++) c[$i]=i
            nk = split("mean_dp het_hom titv missing_pct singletons pct_CA pct_CT z_het_hom z_titv z_missing z_singletons z_nonref z_CA", K, " "); next }
    { b=$c["batch"]; if (!(b in n)) ob[++nb]=b; n[b]++; fl[b] += ($c["n_flags"] > 0)
      for (k=1;k<=nk;k++) V[b, k, n[b]] = $c[K[k]] }
    END { printf "batch\tn\tn_flagged"; for (k=1;k<=nk;k++) printf "\t%s", K[k]; print ""
          for (j=1;j<=nb;j++) { b=ob[j]; printf "%s\t%d\t%d", b, n[b], fl[b]
            for (k=1;k<=nk;k++) { split("", a); for (i=1;i<=n[b];i++) a[i]=V[b,k,i]; printf "\t%.3f", med(a, n[b]) }
            print "" } }' "$OUT_TSV" | { IFS= read -r h; echo "$h"; sort; } > "$BATCH_TSV"
  rm -f "$QC/.sums.tsv" "$QC/.spec.tsv"
  [[ -d "$QC/pca_geno" ]] && echo "[i]  $QC/pca_geno/ is from the first version (no longer used) — safe to delete."
  chgrp -R "$DATA_GROUP" "$QC" 2>/dev/null || true
  print_summary
  echo; echo "[DONE] $OUT_TSV"
  exit 0
fi

if [[ "$MODE" == report ]]; then print_summary; exit 0; fi

# --- status --------------------------------------------------------------------
if [[ "$MODE" == status ]]; then
  echo "[&]  ${TAG} per-sample QC status — $QC"
  for c in $AUTOSOMES; do
    v="$(in_vcf "$c")"
    if chrom_done "$c"; then printf '  [DONE]    %s\n' "$c"
    else printf '  [ ---- ]  %-6s stats %s, genotype table %s, singleton spectrum %s\n' "$c" \
           "$(newer "$(stats_of "$c")" "$v" && echo ok || echo to-do)" "$(newer "$(geno_of "$c")" "$v" && echo ok || echo to-do)" \
           "$(newer "$(spec_of "$c")" "$v" && echo ok || echo to-do)"; fi
  done
  [[ -s "$OUT_TSV" ]] && echo "  [DONE]    table: $OUT_TSV" || echo "  [ ---- ]  table"
  command -v squeue >/dev/null && squeue -u "$USER" -h -o '%.18i %.40j %.8T %.12M %R' | grep "$JOB_BASE" || true
  exit 0
fi

# --- check ---------------------------------------------------------------------
ERR=0
fail() { echo "[X]  $*"; ERR=$((ERR + 1)); }
load_bcftools
echo "[&]  ${TAG} per-sample QC check   ($(date))"
echo "[i]  input  : $VCF_DIR/${TAG}.<chrom>.vqsr.vcf.gz   (PASS sites)"
echo "[i]  output : $QC"
ref_ck=""
for c in $AUTOSOMES; do
  v="$(in_vcf "$c")"
  if ! vcf_done "$v"; then fail "$c: Step 06 VCF (+ .tbi) missing: $v"; continue; fi
  ck="$(bcftools query -l "$v" | cksum)"
  if [[ -z "$ref_ck" ]]; then ref_ck="$ck"; elif [[ "$ck" != "$ref_ck" ]]; then fail "$c: sample names/order differ from chr1"; fi
done
(( ERR )) || echo "[OK] Step 06 VCFs: $N_CHROMS present, same samples"
if (( ERR == 0 )); then
  tmpn="$(mktemp "${TMPDIR:-/tmp}/sqc_names.XXXXXX")"
  bcftools query -l "$(in_vcf chr22)" > "$tmpn"
  sb="$(build_sample_batches "$tmpn")"; rm -f "$tmpn"
  echo "[i]  samples: $(echo "$sb" | wc -l | tr -d ' ')   batches (from ${BATCHES_FILE:-the S04 map dirs}):"
  echo "$sb" | awk -F'\t' '{n[$2]++; if ($3!="-") w[$2]++} END {for (b in n) printf "       %-28s %4d%s\n", b, n[b], (w[b] ? "   watch " w[b] : "")}' | sort
  for s in $WATCH_SAMPLES; do
    hit="$(echo "$sb" | awk -F'\t' -v s="$s" 'function nz(x) { gsub(/_/, "", x); return x }
                                              $3=="sample" && (nz($1)==nz(s) || nz($5)==nz(s)) {print $1 " (" $2 ")"; exit}')"
    if [[ -n "$hit" ]]; then echo "[i]  watch sample $s -> VCF name $hit"; else echo "[!]  watch sample $s is not in the VCF (by VCF name or map label)"; fi
  done
  for b in $WATCH_BATCHES; do echo "$sb" | awk -F'\t' -v b="$b" '$2==b {f=1} END {exit !f}' || fail "watch batch '$b' matches no sample — fix WATCH_BATCHES (names listed above)"; done
  echo "$sb" | awk -F'\t' '$2=="?" {n++} END {exit n>0}' || fail "some samples have no batch (shown as ?) — check the map or use --batches"
fi
if load_r; then echo "[OK] Rscript: $(command -v Rscript)"; else echo "[!]  Rscript not found after 'module load $R_MODULE' — kinship/PCA would be skipped (the table is still written)"; fi
ns_todo=0; ng_todo=0; nsp_todo=0
for c in $AUTOSOMES; do v="$(in_vcf "$c")"
  newer "$(stats_of "$c")" "$v" || ns_todo=$((ns_todo + 1)); newer "$(geno_of "$c")" "$v" || ng_todo=$((ng_todo + 1))
  newer "$(spec_of "$c")" "$v" || nsp_todo=$((nsp_todo + 1)); done
echo "[i]  to (re)do: stats $ns_todo, genotype tables $ng_todo, singleton spectra $nsp_todo  (of $N_CHROMS chromosomes)"
echo
if (( ERR )); then echo "[X]  Check FAILED: $ERR problem(s) above. Nothing submitted."; exit 1; fi
echo "[OK] ready."
[[ "$MODE" == check ]] && { echo "[i]  --check: nothing submitted."; exit 0; }

# --- submit --------------------------------------------------------------------
if [[ "$MODE" != dry ]] && ! command -v sbatch >/dev/null; then echo "[X]  sbatch not found — run this on a FENIX login node."; exit 1; fi
if command -v squeue >/dev/null && squeue -u "$USER" -h -o '%j' | grep -q "^${JOB_BASE}-"; then
  echo "[X]  ${JOB_BASE}-* jobs are already queued/running — wait, or scancel them first."; exit 1
fi
if [[ "$MODE" != dry ]]; then
  mkdir -p "$QC/stats" "$QC/geno" "$QC/spectrum" "$LOG_DIR"
  chgrp "$DATA_GROUP" "$QC" "$QC/stats" "$QC/geno" "$QC/spectrum" 2>/dev/null || true
  chmod g+rwxs "$QC" "$QC/stats" "$QC/geno" "$QC/spectrum" 2>/dev/null || true
fi
exclude="$(awk '/^remote:/{r=1;next} /^[^[:space:]]/{r=0} r && $1=="sbatch_exclude:"{gsub(/"/,"",$2); print $2}' "$CONFIG_FILE")"
common=(--parsable --nodes=1 --ntasks=1 --cpus-per-task=2)
[[ -n "$exclude" ]] && common+=(--exclude="$exclude")
submit() { if [[ "$MODE" == dry ]]; then echo "DRY"; else sbatch "$@"; fi; }
ranges() { echo "$1" | tr ',' '\n' | awk 'NR==1 {s=p=$1; next} $1==p+1 {p=$1; next} {printf "%s%s,", s, (s==p ? "" : "-" p); s=p=$1} END {if (NR) printf "%s%s", s, (s==p ? "" : "-" p)}'; }

echo
echo "[&]  ${TAG} per-sample QC   (jobs ${JOB_BASE}-*, logs $LOG_DIR/${TAG}-SQC-*)"
todo=""; i=0; for c in $AUTOSOMES; do i=$((i + 1)); chrom_done "$c" || todo="${todo:+$todo,}$i"; done
dep=()
if [[ -n "$todo" ]]; then
  jid=$(submit "${common[@]}" --job-name="${JOB_BASE}-stats" --array="$(ranges "$todo")" \
          --mem="$STATS_MEM" --time="${STATS_HOURS}:00:00" --output="$LOG_DIR/${TAG}-SQC-stats-%A_%a.out" \
          --wrap "set -euo pipefail; umask 0027; bash '$SELF' --out '$OUTPUT_ROOT' --worker \"\$SLURM_ARRAY_TASK_ID\"")
  echo "[*]  stats     : array $jid  [$(ranges "$todo")]   $STATS_MEM / ${STATS_HOURS}h each"
  dep=(--dependency="afterok:$jid" --kill-on-invalid-dep=yes)
else echo "[SKIP] stats: done for all chromosomes"; fi
bopt=""; [[ -n "$BATCHES_FILE" ]] && bopt=" --batches '$(readlink -f "$BATCHES_FILE")'"
jid=$(submit "${common[@]}" --job-name="${JOB_BASE}-aggregate" "${dep[@]+"${dep[@]}"}" \
        --mem="$AGG_MEM" --time="${AGG_HOURS}:00:00" --output="$LOG_DIR/${TAG}-SQC-aggregate-%j.out" \
        --wrap "set -euo pipefail; umask 0027; bash '$SELF' --out '$OUTPUT_ROOT'$bopt --aggregate")
echo "[*]  aggregate : job $jid   $AGG_MEM / ${AGG_HOURS}h   ${dep[*]:+(after stats)}"
echo
if [[ "$MODE" == dry ]]; then echo "[i]  --dry-run: nothing submitted."
else
  echo "[i]  Status : bash $0 --status"
  echo "[i]  Report : bash $0 --report   (after it ends; the aggregate log has it too)"
fi

#EOF
