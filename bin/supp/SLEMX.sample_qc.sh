#!/usr/bin/env bash

# =============================================================================
# Title       : SLEmx (lupus) — per-sample QC of the final callset [FENIX]
# Description : Reads the Step 06 VCFs (<out>/vqsr/slemx.chrN.vqsr.vcf.gz), PASS
#               sites only, and writes ONE row per sample to a TSV, so samples
#               that behave differently stand out (watch-list: the Apr 2026
#               batch, Q007, Q040).
#
#               SLURM jobs:
#                 stats      array, one task per chromosome:
#                              bcftools stats -s - (per-sample counts), and
#                              a thinned common-SNP genotype table for PCA
#                 aggregate  1 job after the array: sums the chromosomes,
#                              writes the TSVs, runs the PCA (R)
#               Anything already done is skipped. A chromosome is redone if its
#               VCF is newer than its stats (e.g. after a Step 06 re-apply).
#
#               Per-sample metrics (SNP genotypes unless said otherwise):
#                 mean_dp       FORMAT/DP, mean over the PASS sites the sample has a genotype at
#                 het_hom       het / hom-alt SNP genotypes
#                 titv          Ti/Tv of the sample's non-ref SNP genotypes
#                 missing_pct   % of PASS sites (SNP+indel) with no genotype
#                 singletons    non-ref alleles seen only in this sample
#                 nonref        het + hom-alt SNP genotypes
#               Low depth changes all of these (fewer hets called, more
#               missing). So each z_* column is a DEPTH-ADJUSTED robust z-score:
#               the metric is fitted against log2(mean_dp) over all samples,
#               and z = (residual - median) / (1.4826 * MAD). A sample is
#               compared with what is expected at ITS depth. |z| >= 3 -> flag.
#               PCA: common biallelic SNPs (MAF >= 5%, missing < 5%), one per
#               100 kb, minus long-LD regions; PC1-PC4 in the TSV, and how much
#               of each PC the batch explains (R^2) in the report. In a Mexican
#               cohort PC1/PC2 are mostly ancestry: a high batch R^2 means a
#               batch effect OR a batch recruited from a different population.
#
#               Batch = the directory above the sample dir in the frozen S04
#               map (BAMQC/Batch24/L001/chrom_gvcf -> Batch24). Override with
#               --batches FILE (sample <TAB> batch).
#
# Output      : <out>/sample_qc/slemx.sample_qc.tsv          one row per sample
#               <out>/sample_qc/slemx.sample_qc.batches.tsv  medians per batch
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
Z_FLAG=3                          # |depth-adjusted z| at or above this -> flag
PCA_MAF="0.05"; PCA_MAXMISS="0.05"; PCA_THIN_BP=100000
# Long-range LD regions left out of the PCA (hg38, approximate): MHC,
# 8p23.1 inversion, 17q21.31 inversion.
PCA_EXCLUDE="chr6:25000000-34000000 chr8:8000000-12500000 chr17:45400000-46800000"
R_MODULE="r/4.4.1"                # as in config.yaml remote: modules
STATS_MEM="4G";  STATS_HOURS=12
AGG_MEM="8G";    AGG_HOURS=4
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
    -h|--help)   sed -n '4,52p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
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
geno_of()  { echo "$QC/pca_geno/${TAG}.$1.pca_geno.txt.gz"; }
vcf_done() { [[ -s "$1" && -s "$1.tbi" ]]; }
# Done = both outputs exist and are newer than the VCF they came from.
chrom_done() { local s g v; s="$(stats_of "$1")"; g="$(geno_of "$1")"; v="$(in_vcf "$1")"
               [[ -s "$s" && -s "$g" && "$s" -nt "$v" && "$g" -nt "$v" ]]; }
chrom_at() { echo "$AUTOSOMES" | tr ' ' '\n' | sed -n "${1}p"; }
OUT_TSV="$QC/${TAG}.sample_qc.tsv"
BATCH_TSV="$QC/${TAG}.sample_qc.batches.tsv"
SB_TSV="$QC/${TAG}.sample_batches.tsv"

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
  v="$(in_vcf "$c")"; s="$(stats_of "$c")"; g="$(geno_of "$c")"
  vcf_done "$v" || { echo "<ERROR> missing VCF or index: $v"; exit 1; }
  mkdir -p "$(dirname "$s")" "$(dirname "$g")"
  t0=$EPOCHSECONDS
  echo "<START> $c  $v   (node $(hostname))"
  # Two passes over the VCF, at the same time (2 CPUs).
  ( set -o pipefail
    bcftools stats -f PASS -s - "$v" > "$s.tmp" && mv -f "$s.tmp" "$s" ) &
  p1=$!
  ( set -o pipefail
    bcftools view -f PASS -m2 -M2 -v snps -i "MAF>=$PCA_MAF && F_MISSING<$PCA_MAXMISS" -Ou "$v" \
    | bcftools query -f '%CHROM\t%POS[\t%GT]\n' \
    | awk -F'\t' -v w="$PCA_THIN_BP" -v ex="$PCA_EXCLUDE" '
        BEGIN { n = split(ex, E, " ")
                for (i = 1; i <= n; i++) { split(E[i], a, "[:-]"); XC[i]=a[1]; XS[i]=a[2]; XE[i]=a[3] }
                last = -1 }
        { for (i = 1; i <= n; i++) if ($1 == XC[i] && $2 >= XS[i] && $2 <= XE[i]) next
          win = int($2 / w); if (win == last) next; last = win
          s = ""
          for (i = 3; i <= NF; i++) {          # dosage of ALT: 0/1/2, 9 = missing
            gt = $i
            if (gt ~ /\./) d = 9; else d = (substr(gt,1,1) == "1") + (substr(gt,3,1) == "1")
            s = s d }
          print $1 "\t" $2 "\t" s }' \
    | gzip -c > "$g.tmp" && mv -f "$g.tmp" "$g" ) &
  p2=$!
  rc=0; wait "$p1" || rc=1; wait "$p2" || rc=$((rc + 2))
  if (( rc )); then rm -f "$s.tmp" "$g.tmp"; echo "<ERROR> $c failed (code $rc: 1=stats 2=pca geno 3=both)"; exit 1; fi
  echo "[i]  PSC rows: $(grep -c '^PSC' "$s")   PCA SNPs: $(gzip -dc "$g" | wc -l | tr -d ' ')"
  echo "<SUCCESS> $c  [$(( (EPOCHSECONDS - t0) / 60 )) min]"
  echo "[DONE] $s"
  exit 0
fi

# --- summary printer (aggregate + report) --------------------------------------
print_summary() {
  [[ -s "$OUT_TSV" ]] || { echo "[X]  no table yet: $OUT_TSV"; exit 1; }
  echo
  echo "[i]  $(($(wc -l < "$OUT_TSV") - 1)) samples   ->  $OUT_TSV"
  echo "[i]  z = depth-adjusted robust z-score; flag at |z| >= $Z_FLAG"
  echo
  echo "[i]  Per batch (medians)  ->  $BATCH_TSV"
  column -t -s $'\t' "$BATCH_TSV" | sed 's/^/     /'
  echo
  # header -> column numbers
  local hdr; hdr="$(head -1 "$OUT_TSV")"
  awk -F'\t' -v OFS='\t' '
    NR==1 { for (i=1;i<=NF;i++) c[$i]=i
            print "sample","batch","watch","mean_dp","het_hom","titv","missing_pct","singletons","flags"; next }
    $c["n_flags"] > 0 || $c["watch"] != "-" {
            print $c["sample"], $c["batch"], $c["watch"], $c["mean_dp"], $c["het_hom"], $c["titv"],
                  $c["missing_pct"], $c["singletons"], ($c["flags"] == "-" ? "" : $c["flags"]) }' "$OUT_TSV" \
    > "$QC/.summary.tmp"
  local nf; nf=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; next} $c["n_flags"]>0{n++} END{print n+0}' "$OUT_TSV")
  echo "[i]  Flagged samples: $nf   (plus every watch-list sample, flagged or not)"
  { head -1 "$QC/.summary.tmp"; tail -n +2 "$QC/.summary.tmp" | sort -t$'\t' -k3,3r -k1,1; } \
    | column -t -s $'\t' | sed 's/^/     /'
  rm -f "$QC/.summary.tmp"
  if [[ -s "$QC/${TAG}.pca.eigen.tsv" ]]; then
    echo
    echo "[i]  PCA ($(cat "$QC/${TAG}.pca.nsnps" 2>/dev/null || echo '?') SNPs): % variance and R^2 with batch  ->  $QC/${TAG}.pca.pdf"
    column -t -s $'\t' "$QC/${TAG}.pca.eigen.tsv" | head -7 | sed 's/^/     /'
    echo "[i]  R^2 > ~0.2 on a top PC: look at the plot — batch effect or a different population."
  else
    echo; echo "[!]  no PCA (R not available, or it failed — see the aggregate log)"
  fi
}

# --- aggregate -----------------------------------------------------------------
if [[ "$MODE" == aggregate ]]; then
  load_bcftools
  miss=""; for c in $AUTOSOMES; do chrom_done "$c" || miss="$miss $c"; done
  [[ -z "$miss" ]] || { echo "[X]  stats missing or older than the VCF for:$miss  — submit first"; exit 1; }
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
  echo "[i]  summed $N_CHROMS chromosomes, $ns samples"

  # 2) Metrics + depth-adjusted robust z (OLS on log2 depth, then median/MAD of residuals).
  awk -F'\t' -v OFS='\t' -v zf="$Z_FLAG" '
    function med(a, m,   b, i, j, t) { for (i=1;i<=m;i++) b[i]=a[i]
      for (i=2;i<=m;i++) { t=b[i]; for (j=i-1; j>=1 && b[j]>t; j--) b[j+1]=b[j]; b[j+1]=t }
      return (m % 2) ? b[(m+1)/2] : (b[m/2] + b[m/2+1]) / 2 }
    function zscore(k,   i, sx, sy, sxx, sxy, b, a, r, md, ad, mad) {
      sx=sy=sxx=sxy=0
      for (i=1;i<=N;i++) { sx+=X[i]; sy+=M[k,i]; sxx+=X[i]*X[i]; sxy+=X[i]*M[k,i] }
      b = (N*sxx - sx*sx) ? (N*sxy - sx*sy) / (N*sxx - sx*sx) : 0; a = (sy - b*sx) / N
      for (i=1;i<=N;i++) r[i] = M[k,i] - (a + b*X[i])
      md = med(r, N); for (i=1;i<=N;i++) ad[i] = (r[i] > md) ? r[i]-md : md-r[i]
      mad = 1.4826 * med(ad, N)
      for (i=1;i<=N;i++) Z[k,i] = mad ? (r[i]-md)/mad : 0 }
    NR==FNR { B[$1]=$2; W[$1]=$3; next }
    { N++; S[N]=$1; nrec=$2; rr=$3; ha=$4; he=$5; ts=$6; tv=$7; dp=$9; sg=$10; ms=$11
      DP[N]=dp; HE[N]=he; HA[N]=ha; IH[N]=$12; IA[N]=$13; SG[N]=sg
      HH[N]=ha ? he/ha : 0; TT[N]=tv ? ts/tv : 0; MP[N]=nrec ? 100*ms/nrec : 0; NR_[N]=he+ha
      X[N] = (dp > 0) ? log(dp)/log(2) : 0
      M[1,N]=HH[N]; M[2,N]=TT[N]; M[3,N]=MP[N]; M[4,N]=log(sg+1)/log(10); M[5,N]=NR_[N] }
    END {
      split("het_hom titv missing singletons nonref", K, " ")
      for (k=1;k<=5;k++) zscore(k)
      print "sample","batch","watch","mean_dp","nonref","het","hom_alt","het_hom","titv","missing_pct", \
            "singletons","indel_het","indel_hom","z_het_hom","z_titv","z_missing","z_singletons","z_nonref","n_flags","flags"
      for (i=1;i<=N;i++) {
        f=""; nf=0
        for (k=1;k<=5;k++) if (Z[k,i] >= zf || Z[k,i] <= -zf) { nf++; f = f (f?";":"") sprintf("%s:%+.1f", K[k], Z[k,i]) }
        print S[i], (S[i] in B ? B[S[i]] : "?"), (S[i] in W ? W[S[i]] : "-"), sprintf("%.2f", DP[i]), NR_[i], HE[i], HA[i],
              sprintf("%.3f", HH[i]), sprintf("%.3f", TT[i]), sprintf("%.3f", MP[i]), SG[i], IH[i], IA[i],
              sprintf("%.2f", Z[1,i]), sprintf("%.2f", Z[2,i]), sprintf("%.2f", Z[3,i]), sprintf("%.2f", Z[4,i]), sprintf("%.2f", Z[5,i]),
              nf, (f ? f : "-") } }
  ' "$SB_TSV" "$QC/.sums.tsv" > "$OUT_TSV.tmp"

  # 3) PCA (R, base only). Adds PC1-PC4 to the table when it works.
  pca_ok=false
  if load_r; then
    cat > "$QC/.pca.R" <<'REOF'
args <- commandArgs(TRUE); qc <- args[1]; tag <- args[2]; chroms <- strsplit(args[3], " ")[[1]]
smp <- readLines(file.path(qc, ".vcf_samples.txt"))
sb  <- read.delim(file.path(qc, paste0(tag, ".sample_batches.tsv")), header = FALSE, colClasses = "character")
batch <- sb$V2[match(smp, sb$V1)]; batch[is.na(batch)] <- "?"
rows <- unlist(lapply(chroms, function(c) {
  f <- file.path(qc, "pca_geno", paste0(tag, ".", c, ".pca_geno.txt.gz"))
  sapply(strsplit(readLines(f), "\t"), `[`, 3) }))
G <- do.call(rbind, lapply(strsplit(rows, ""), as.integer))          # SNPs x samples
stopifnot(ncol(G) == length(smp))
G[G == 9] <- NA
p <- rowMeans(G, na.rm = TRUE) / 2
keep <- p > 0 & p < 1; G <- G[keep, , drop = FALSE]; p <- p[keep]
Z <- (G - 2 * p) / sqrt(2 * p * (1 - p)); Z[is.na(Z)] <- 0         # missing -> mean
sv <- svd(t(Z) / sqrt(nrow(Z)), nu = 10, nv = 0)
pcs <- sv$u %*% diag(sv$d[1:10]); colnames(pcs) <- paste0("PC", 1:10)
ve <- 100 * sv$d^2 / sum(sv$d^2)
r2 <- sapply(1:10, function(k) if (length(unique(batch)) > 1) summary(lm(pcs[, k] ~ factor(batch)))$r.squared else NA)
write.table(data.frame(sample = smp, batch = batch, round(pcs, 5)), file.path(qc, paste0(tag, ".pca.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(PC = paste0("PC", 1:10), pct_var = round(ve[1:10], 2), R2_batch = round(r2, 3)),
            file.path(qc, paste0(tag, ".pca.eigen.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(as.character(nrow(G)), file.path(qc, paste0(tag, ".pca.nsnps")))
b <- factor(batch); cols <- rainbow(nlevels(b), v = 0.8)[b]
pdf(file.path(qc, paste0(tag, ".pca.pdf")), width = 13, height = 5)
layout(matrix(1:3, 1), widths = c(2, 2, 1)); par(mar = c(4, 4, 2, 1))
for (pr in list(c(1, 2), c(3, 4))) {
  plot(pcs[, pr[1]], pcs[, pr[2]], col = cols, pch = 19, cex = 0.8,
       xlab = sprintf("PC%d (%.1f%%)", pr[1], ve[pr[1]]), ylab = sprintf("PC%d (%.1f%%)", pr[2], ve[pr[2]]))
  w <- sb$V3[match(smp, sb$V1)] %in% "sample"
  if (any(w)) text(pcs[w, pr[1]], pcs[w, pr[2]], smp[w], pos = 3, cex = 0.6)
}
par(mar = c(0, 0, 0, 0)); plot.new(); legend("center", legend = levels(b), col = rainbow(nlevels(b), v = 0.8), pch = 19, cex = 0.9, title = "batch")
invisible(dev.off())
REOF
    if Rscript "$QC/.pca.R" "$QC" "$TAG" "$AUTOSOMES"; then pca_ok=true
    else echo "[!]  PCA failed (R error above) — the table is written without PCs"; fi
  else
    echo "[!]  Rscript not found (module load $R_MODULE) — the table is written without PCs"
  fi
  if $pca_ok; then
    awk -F'\t' -v OFS='\t' 'NR==FNR { if (FNR>1) P[$1]=$3 OFS $4 OFS $5 OFS $6; next }
                            FNR==1 { print $0, "PC1", "PC2", "PC3", "PC4"; next }
                            { print $0, ($1 in P ? P[$1] : "NA" OFS "NA" OFS "NA" OFS "NA") }' \
        "$QC/${TAG}.pca.tsv" "$OUT_TSV.tmp" > "$OUT_TSV.tmp2" && mv -f "$OUT_TSV.tmp2" "$OUT_TSV.tmp"
  else
    rm -f "$QC/${TAG}.pca.tsv" "$QC/${TAG}.pca.eigen.tsv" "$QC/${TAG}.pca.nsnps"
  fi
  mv -f "$OUT_TSV.tmp" "$OUT_TSV"

  # 4) Per-batch medians.
  awk -F'\t' -v OFS='\t' '
    function med(a, m,   b, i, j, t) { for (i=1;i<=m;i++) b[i]=a[i]
      for (i=2;i<=m;i++) { t=b[i]; for (j=i-1; j>=1 && b[j]>t; j--) b[j+1]=b[j]; b[j+1]=t }
      return (m % 2) ? b[(m+1)/2] : (b[m/2] + b[m/2+1]) / 2 }
    NR==1 { for (i=1;i<=NF;i++) c[$i]=i
            nk = split("mean_dp het_hom titv missing_pct singletons z_het_hom z_titv z_missing z_singletons z_nonref", K, " "); next }
    { b=$c["batch"]; if (!(b in n)) ob[++nb]=b; n[b]++; fl[b] += ($c["n_flags"] > 0)
      for (k=1;k<=nk;k++) V[b, k, n[b]] = $c[K[k]] }
    END { printf "batch\tn\tn_flagged"; for (k=1;k<=nk;k++) printf "\t%s", K[k]; print ""
          for (j=1;j<=nb;j++) { b=ob[j]; printf "%s\t%d\t%d", b, n[b], fl[b]
            for (k=1;k<=nk;k++) { delete a; for (i=1;i<=n[b];i++) a[i]=V[b,k,i]; printf "\t%.3f", med(a, n[b]) }
            print "" } }' "$OUT_TSV" | { IFS= read -r h; echo "$h"; sort; } > "$BATCH_TSV"
  rm -f "$QC/.sums.tsv"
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
    if chrom_done "$c"; then printf '  [DONE]    %s\n' "$c"
    elif [[ -s "$(stats_of "$c")" ]]; then printf '  [stale]   %s  (VCF newer than stats, or PCA table missing)\n' "$c"
    else printf '  [ ---- ]  %s\n' "$c"; fi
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
if load_r; then echo "[OK] Rscript: $(command -v Rscript)"; else echo "[!]  Rscript not found after 'module load $R_MODULE' — the PCA would be skipped (the table is still written)"; fi
todo=0; for c in $AUTOSOMES; do chrom_done "$c" || todo=$((todo + 1)); done
echo "[i]  chromosomes to (re)do: $todo of $N_CHROMS"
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
  mkdir -p "$QC/stats" "$QC/pca_geno" "$LOG_DIR"
  chgrp "$DATA_GROUP" "$QC" "$QC/stats" "$QC/pca_geno" 2>/dev/null || true
  chmod g+rwxs "$QC" "$QC/stats" "$QC/pca_geno" 2>/dev/null || true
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
