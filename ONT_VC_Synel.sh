#!/bin/bash

# =============================================================================
# ont_VC_Synel.sh  -->  ONT workflow for a sample batch: 1) read QC -> 2) mapping -> small variants: 3) Clair3 + 4) breseq -> 5) TSV -> 6) structural variants: Sniffles
#
# Usage:  ./ont_VC_Synel.sh BATCH_FOLDER [STEPS]
#   BATCH_FOLDER  any folder with a FASTQ/ subfolder: a path (absolute or relative)
#                 or just the name of a batch inside ONT/ (e.g. ONT_n2_262704)
#   STEPS         comma-separated list of: qc,map,clair3,breseq,tsv,sv   (default: all six)
#
# Examples:
#   ./ont_VC_Synel.sh ONT_n2_262704
#   ./ont_VC_Synel.sh /path/to/any/run clair3,breseq,tsv
#   ./ont_VC_Synel.sh ONT_n2_262704 tsv                                            # only rebuild the tables (fast)
#   ./ont_VC_Synel.sh ONT_n2_262704 sv                                             # only Sniffles
#
# Output, inside the batch folder (each step first deletes its previous output):
#   QC/   alignment/ (+ coverage_summary.tsv)   clair3_results/   breseq_results/   sniffles_results/<sample>.vcf   pipeline_<date>.log

#   clair3_variants_complete.tsv         PASS Clair3 variants, all samples (VCF coordinates)
#   breseq_variants_<AF%>.tsv            breseq SNP/SUB/DEL/INS with frequency >= MIN_AF, all samples (VCF-style POS/REF/ALT, see step 5b)
#   small_variants_merged_<AF%>.tsv      MAIN TABLE: one variation per row, both tools, with gene annotation (see step 5c)
#                                                    (<AF%> = MIN_AF as a 3-digit percentage: MIN_AF=0.2 -> 020)
#   sniffles_SVs.tsv                     Sniffles SVs (default minimum length ~50 bp), all samples, one row per SV (see step 6)
#
# Note: breseq maps the FASTQ files itself; it does not use the minimap2 BAMs
# =============================================================================

set -eo pipefail   # (no -u: micromamba activation scripts are not nounset-safe)

[[ $# -ge 1 && "$1" != "-h" && "$1" != "--help" ]] || { sed -n '2,/^# =====/p' "$0" | sed '$d;s/^# \{0,1\}//'; exit 0; }

P="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"                       # ONT/ (this script lives next to ref_ONT/ and the Clair3 model)
ENVS=/home/fernando/envs                                                # micromamba envs: nanoqc samtools minimap2 clair3 bcftools breseq sniffles2
REF="$P/ref_ONT/GCF_000012525.1_ASM1252v1_genomic.fna"                  # minimap2 + Clair3 (Synel: 1 chr + 1 pls)
GBK="$P/ref_ONT/GCF_000012525.1_ASM1252v1_genomic.gbk"                  # breseq + gene annotation (same contig names as the .fna)
CLAIR3_MODEL="$P/r1041_e82_400bps_sup_v430_bacteria_finetuned"          # Clair3 bacterial model
CLAIR3_VCF=merge_output.vcf.gz                                          # Clair3 final calls
MIN_AF=0.2                                                              # tables: minimum breseq AF kept (applied only at POST-FILTERING)
AF_TAG=$(awk -v m="$MIN_AF" 'BEGIN { printf "%03d", m * 100 + 0.5 }')   # file-name tag, whole percent: 0.2 -> 020
WINDOW=15                                                               # main table: calls <= WINDOW bp apart share an EVENT id
T=36

# Batch folder: as given (path) or, if it does not exist, as a subfolder of ONT/
[[ -d "${1%/}" ]] && WF="$(realpath "${1%/}")" || WF="$P/${1%/}"
[[ -d "$WF" ]] || { echo "Folder not found: $1" >&2; exit 1; }
BATCH="$(basename "$WF")"

STEPS="${2:-qc,map,clair3,breseq,tsv,sv}"
for s in ${STEPS//,/ }; do [[ " qc map clair3 breseq tsv sv " == *" $s "* ]] || { echo "Unknown step: $s" >&2; exit 1; }; done
want() { [[ ",$STEPS," == *",$1,"* ]]; }
name() { basename "$1" .fastq.gz; }
clean() { sed 's/_\([0-9]\+\)_\1\(_\|$\)/_\1\2/'; }                     # sample name in the tables: X_5_5 -> X_5 and X_1_1_Y -> X_1_Y

[[ -s "$REF" ]] || { echo "Reference not found: $REF" >&2; exit 1; }
FASTQS=("$WF"/FASTQ/*.fastq.gz)
[[ -e "${FASTQS[0]}" ]] || { echo "No FASTQ files in $WF/FASTQ" >&2; exit 1; }

exec > >(tee -a "$WF/pipeline_$(date +%Y%m%d_%H%M%S).log") 2>&1
echo "== $BATCH | ${#FASTQS[@]} samples | steps: $STEPS | threads: $T"
eval "$(micromamba shell hook --shell bash)"

## 1. QC
if want qc; then
    echo "== qc"; micromamba activate "$ENVS/nanoqc"
    for F in "${FASTQS[@]}"; do
        S=$(name "$F"); echo "  $S"
        rm -rf -- "$WF/QC/${S}_QC"; mkdir -p "$WF/QC/${S}_QC"
        nanoQC -o "$WF/QC/${S}_QC" "$F"
    done
fi

## 2. MAPPING
if want map; then
    echo "== map"; mkdir -p "$WF/alignment"; micromamba activate "$ENVS/minimap2"
    command -v samtools >/dev/null || export PATH="$ENVS/samtools/bin:$PATH"
    samtools faidx "$REF"                                                                     # .fai needed by Clair3
    COV="$WF/alignment/coverage_summary.tsv"
    printf 'sample\trname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n' > "$COV"
    for F in "${FASTQS[@]}"; do
        S=$(name "$F"); echo "  $S"; BAM="$WF/alignment/$S.sorted.bam"
        minimap2 -ax map-ont -t "$T" "$REF" "$F" | samtools sort -@ "$T" -o "$BAM"
        samtools index -@ "$T" "$BAM"
        samtools coverage "$BAM" | tail -n +2 | S="$S" awk 'BEGIN{FS=OFS="\t"} {print ENVIRON["S"], $0}' >> "$COV"
    done
    column -t -s $'\t' "$COV" 2>/dev/null || cat "$COV"
fi

## 3. CLAIR3
if want clair3; then
    echo "== clair3"; micromamba activate "$ENVS/clair3"
    for F in "${FASTQS[@]}"; do
        S=$(name "$F"); echo "  $S"; OUT="$WF/clair3_results/$S"; BAM="$WF/alignment/$S.sorted.bam"
        [[ -s "$BAM" ]] || { echo "Missing $BAM (run the 'map' step first)" >&2; exit 1; }
        rm -rf -- "$OUT"; mkdir -p "$OUT"
        run_clair3.sh --bam_fn="$BAM" --ref_fn="$REF" --output="$OUT" --threads="$T" \
            --model_path="$CLAIR3_MODEL" --platform=ont --include_all_ctgs --remove_intermediate_dir \
            --snp_min_af=0.0001 --indel_min_af=0.0001 --qual=5 --no_phasing_for_fa

        # --no_phasing_for_fa
    done
fi

## 4. BRESEQ
if want breseq; then
    echo "== breseq"; micromamba activate "$ENVS/breseq"
    if [[ -s "$GBK" ]]; then BREF="$GBK"; else BREF="$REF"; echo "  WARNING: $GBK not found -> using the FASTA (no gene annotation)"; fi
    mkdir -p "$WF/breseq_results"
    for F in "${FASTQS[@]}"; do
        S=$(name "$F"); echo "  $S"; OUT="$WF/breseq_results/$S"
        rm -rf -- "$OUT"
        breseq -j "$T" --polymorphism-prediction -r "$BREF" -n "$S" -o "$OUT" "$F"
    done
fi

## 5. TSV: variant tables of all samples
if want tsv; then
    echo "== tsv"; micromamba activate "$ENVS/bcftools"
    VCFS=("$WF"/clair3_results/*/"$CLAIR3_VCF")
    [[ -e "${VCFS[0]}" ]] || { echo "No $CLAIR3_VCF in $WF/clair3_results (run the 'clair3' step first)" >&2; exit 1; }

    # 5a. Clair3: PASS variants
    TSV="$WF/clair3_variants_complete.tsv"
    printf 'SAMPLE\tCHR\tPOS\tREF\tALT\tGT\tGQ\tDP\tAF\n' > "$TSV"
    for VCF in "${VCFS[@]}"; do
        S=$(basename "$(dirname "$VCF")" | clean)
        bcftools view -f PASS "$VCF" \
            | bcftools query -f "${S}\t%CHROM\t%POS\t%REF\t%ALT\t[%GT]\t[%GQ]\t[%DP]\t[%AF]\n" \
            | sed 's:\([0-9]\)/\([0-9]\):\1|\2:'                                                   # 0/1 -> 0|1 (avoids Excel date conversion)
    done >> "$TSV"

    if [[ -d "$WF/breseq_results" ]]; then
        # 5b. breseq: SNP/SUB/DEL/INS with frequency >= MIN_AF, written like a VCF (POS/REF/ALT as in the Clair3 table)
        #     breseq's GD file has no reference base, so REF is read from the reference FASTA ($REF). Conventions of the GD file:
        #     SNP/SUB at POS (SUB covers SIZE bases), DEL starts at POS (first deleted base), INS goes after POS.
        #     VCF style: DEL -> POS-1 (base before), REF = base before + deleted bases, ALT = base before;
        #                INS -> POS, REF = base at POS, ALT = that base + inserted bases. Contig names are the .gbk ones (no .1)
        BTSV="$WF/breseq_variants_${AF_TAG}.tsv"
        printf 'SAMPLE\tCHR\tPOS\tREF\tALT\tTYPE\tAF\n' > "$BTSV"
        for GD in "$WF"/breseq_results/*/output/output.gd; do
            [[ -e "$GD" ]] || continue
            S=$(basename "$(dirname "$(dirname "$GD")")" | clean)
            awk -F'\t' -v OFS='\t' -v s="$S" -v m="$MIN_AF" '
                function fetch(c, a, b,   out, i, x, y, l, st, en) {
                    if (!(c in lw) || a < 1) return ""
                    out = ""; x = int((a - 1) / lw[c]) + 1; y = int((b - 1) / lw[c]) + 1
                    for (i = x; i <= y; i++) {
                        l = ln[c, i]; st = (i == x) ? (a - 1) % lw[c] + 1 : 1; en = (i == y) ? (b - 1) % lw[c] + 1 : lw[c]
                        out = out substr(l, st, en - st + 1) }
                    return toupper(out)
                }
                NR == FNR {                                   # 1st file: reference FASTA (header ">NC_007604.1 ..." -> NC_007604)
                    if ($0 ~ /^>/) { nm = substr($0, 2); sub(/[ \t].*/, "", nm); sub(/\.[0-9]+$/, "", nm); next }
                    nl[nm]++; ln[nm, nl[nm]] = $0; if (!(nm in lw)) lw[nm] = length($0)
                    next }
                $1 ~ /^(SNP|SUB|DEL|INS)$/ {                  # 2nd file: breseq GD
                    f = 1; for (i = 1; i <= NF; i++) if ($i ~ /^frequency=/) f = substr($i, 11) + 0
                    if (f < m) next
                    c = $4; p = $5 + 0
                    if ($1 == "SNP")      { ref = fetch(c, p, p);          alt = $6 }
                    else if ($1 == "SUB") { ref = fetch(c, p, p + $6 - 1); alt = $7 }
                    else if ($1 == "DEL") { p = p - 1; ref = fetch(c, p, p + $6); alt = substr(ref, 1, 1) }
                    else                  { ref = fetch(c, p, p);          alt = ref $6 }
                    if (ref == "") { ref = "NA"; alt = "NA"; bad++ }
                    print s, c, p, ref, alt, $1, sprintf("%.3f", f) }
                END { if (bad) print "  WARNING: " bad " breseq call(s) of " s " without reference base (contig not found in the FASTA, or POS 1)" > "/dev/stderr" }
            ' "$REF" "$GD"
        done >> "$BTSV"

        # 5c. MAIN TABLE, one variation per row (Clair3 + breseq + gene annotation from the .gbk)
        #     - POS/REF/ALT follow the VCF convention for both tools (indels: POS = base before the event). Alleles longer than 30 nt
        #       are shortened in this table only (first 10 nt + length)
        #     - identical calls of both tools (same contig, POS, REF and ALT) are merged into one row with both AFs; a call seen by
        #       one tool only has "-" in the other AF. TYPE: SNP, SUB (same-length MNP), INS, DEL or COMPLEX (from REF/ALT lengths)
        #     - EVENT: rows are sorted by position and a row joins the current event when it starts <= WINDOW bp after the last base
        #       affected so far (chain rule: A~B and B~C put A, B and C together); sample and contig must match. Type, tool, AF and
        #       gene are NOT considered. EVENT_CALLED_BY = clair3, breseq or both (any row of the event with an AF from each tool)
        #     - GENE / LOCUS_TAG / PRODUCT: read from the .gbk features CDS, tRNA, rRNA, tmRNA, ncRNA and misc_RNA that overlap
        #       the variant (several -> joined with ";"). If the CDS has no /gene, the /gene of the "gene" feature with the same
        #       /locus_tag is used. "-" = not in the .gbk; no overlapping feature -> "intergenic"
        FEAT="$(mktemp)"; trap 'rm -f "$FEAT"' EXIT
        if [[ -s "$GBK" ]]; then
            awk '
                function finish(   loc, n, a, i, s, e) {
                    gsub(/"/, "", gene); gsub(/"/, "", tag); gsub(/"/, "", prod)
                    if (ftype == "gene") {
                        if (tag != "") gname[tag] = gene
                    } else if (ftype ~ /^(CDS|tRNA|rRNA|tmRNA|ncRNA|misc_RNA)$/) {
                        loc = floc; gsub(/[^0-9]+/, " ", loc); n = split(loc, a, " "); s = a[1] + 0; e = s
                        for (i = 2; i <= n; i++) { if (a[i] + 0 < s) s = a[i] + 0; if (a[i] + 0 > e) e = a[i] + 0 }
                        nr++; rc[nr] = contig; rs[nr] = s; re[nr] = e; rtp[nr] = ftype; rg[nr] = gene; rt[nr] = tag; rp[nr] = prod
                    }
                    ftype = ""; floc = ""; gene = ""; tag = ""; prod = ""; cur = ""
                }
                BEGIN { sp = sprintf("%21s", "") }
                /^LOCUS/                { finish(); contig = $2; infeat = 0; next }
                /^FEATURES/             { infeat = 1; next }
                /^(ORIGIN|CONTIG|\/\/)/ { finish(); infeat = 0; next }
                !infeat                 { next }
                substr($0, 1, 5) == "     " && substr($0, 6, 1) != " " { finish(); ftype = $1; floc = $2; cur = "loc"; next }
                substr($0, 1, 21) == sp && substr($0, 22, 1) == "/" {
                    q = substr($0, 22); name = q; sub(/=.*/, "", name); val = ""
                    if (index(q, "=")) { val = q; sub(/^[^=]*=/, "", val) }
                    cur = (name == "/gene") ? "gene" : (name == "/locus_tag") ? "tag" : (name == "/product") ? "prod" : "other"
                    if (cur == "gene") gene = val; else if (cur == "tag") tag = val; else if (cur == "prod") prod = val
                    next }
                { t = $0; sub(/^ +/, "", t)
                  if (cur == "loc") floc = floc t
                  else if (cur == "gene") gene = gene " " t
                  else if (cur == "tag") tag = tag " " t
                  else if (cur == "prod") prod = prod " " t }
                END { for (i = 1; i <= nr; i++) {
                        g = rg[i]
                        if (g == "" && (rt[i] in gname)) g = gname[rt[i]]
                        print rc[i] "\t" rs[i] "\t" re[i] "\t" rtp[i] "\t" (g == "" ? "-" : g) "\t" (rt[i] == "" ? "-" : rt[i]) "\t" (rp[i] == "" ? "-" : rp[i]) } }' "$GBK" > "$FEAT"
        else
            echo "  WARNING: $GBK not found -> no gene annotation"
        fi

        MRG="$WF/small_variants_merged_${AF_TAG}.tsv"
        printf 'SAMPLE\tCONTIG\tPOS\tREF\tALT\tTYPE\tCLAIR3_AF\tBRESEQ_AF\tCALLED_BY\tEVENT\tEVENT_CALLED_BY\tGENE\tLOCUS_TAG\tPRODUCT\n' > "$MRG"
        awk -F'\t' -v OFS='\t' '
            function short(x) { return length(x) > 30 ? substr(x, 1, 10) ".." length(x) "bp" : x }
            function vtype(r, a,   lr, la) {
                lr = length(r); la = length(a)
                if (lr == 1 && la == 1) return "SNP"
                if (lr == la) return "SUB"
                if (lr == 1) return "INS"
                if (la == 1) return "DEL"
                return "COMPLEX"
            }
            function add(s, c, p, r, a, tool, af,   k, n) {
                k = s SUBSEP c SUBSEP p SUBSEP r SUBSEP a
                if (!(k in idx)) { idx[k] = ++nr; rs[nr] = s; rc[nr] = c; rp[nr] = p; rr[nr] = r; ra[nr] = a; re[nr] = p + length(r) - 1; ca[nr] = "-"; ba[nr] = "-" }
                n = idx[k]
                if (tool == "clair3") ca[n] = sprintf("%.3f", af); else ba[n] = sprintf("%.3f", af)
            }
            function annot(c, a, b,   i, g, t, p) {
                if (nf == 0) { AG = "-"; AT = "-"; AP = "-"; return }
                g = ""; t = ""; p = ""
                for (i = 1; i <= nf; i++) if (fc[i] == c && fs[i] <= b && fe[i] >= a) {
                    g = g (g == "" ? "" : ";") fg[i]; t = t (t == "" ? "" : ";") ft[i]; p = p (p == "" ? "" : ";") fp[i] }
                if (g == "") { g = "intergenic"; t = "intergenic"; p = "-" }
                AG = g; AT = t; AP = p
            }
            FILENAME == ARGV[1] { nf++; fc[nf] = $1; fs[nf] = $2 + 0; fe[nf] = $3 + 0; fg[nf] = $5; ft[nf] = $6; fp[nf] = $7; next }
            FILENAME == ARGV[2] {                           # Clair3 table: SAMPLE CHR POS REF ALT GT GQ DP AF
                if (FNR == 1) next
                c = $2; sub(/\.[0-9]+$/, "", c); add($1, c, $3 + 0, $4, $5, "clair3", $9 + 0); next }
            FILENAME == ARGV[3] {                           # breseq table: SAMPLE CHR POS REF ALT TYPE AF
                if (FNR == 1) next
                add($1, $2, $3 + 0, $4, $5, "breseq", $7 + 0) }
            END { for (i = 1; i <= nr; i++) { annot(rc[i], rp[i], re[i]); print rs[i], rc[i], rp[i], re[i], short(rr[i]), short(ra[i]), vtype(rr[i], ra[i]), ca[i], ba[i], AG, AT, AP } }
        ' "$FEAT" "$TSV" "$BTSV" \
        | LC_ALL=C sort -t $'\t' -k1,1 -k2,2 -k3,3n -k5,5 -k6,6 \
        | awk -F'\t' -v OFS='\t' -v w="$WINDOW" '
            function flush(   i, sup) {
                if (n == 0) return
                sup = (anyc && anyb) ? "both" : (anyc ? "clair3" : "breseq")
                for (i = 1; i <= n; i++) print pre[i], "E" ev, sup, post[i]
                n = 0; anyc = 0; anyb = 0
            }
            { if (!(n > 0 && $1 == s && $2 == c && $3 - mx <= w)) { flush(); ev++; s = $1; c = $2; mx = $4 + 0 }
              if ($4 + 0 > mx) mx = $4 + 0
              cb = ($8 != "-" && $9 != "-") ? "both" : ($8 != "-" ? "clair3" : "breseq")
              if ($8 != "-") anyc = 1; if ($9 != "-") anyb = 1
              n++; pre[n] = $1 OFS $2 OFS $3 OFS $5 OFS $6 OFS $7 OFS $8 OFS $9 OFS cb; post[n] = $10 OFS $11 OFS $12 }
            END { flush() }' >> "$MRG"
        echo "  tables: $(basename "$TSV") | $(basename "$BTSV") | $(basename "$MRG")"
    else
        echo "  no breseq_results/ -> only the Clair3 table was written"
    fi
fi

## 6. SNIFFLES: structural variants (mosaic mode: low-frequency SVs are reported together with the germline ones)
#               default minimum SV length: ~50 bp
if want sv; then
    echo "== sv"; micromamba activate "$ENVS/sniffles2"
    mkdir -p "$WF/sniffles_results"
    for F in "${FASTQS[@]}"; do
        S=$(name "$F"); echo "  $S"; BAM="$WF/alignment/$S.sorted.bam"; OUT="$WF/sniffles_results/$S.vcf"
        [[ -s "$BAM" ]] || { echo "Missing $BAM (run the 'map' step first)" >&2; exit 1; }
        rm -f -- "$OUT"
        sniffles --input "$BAM" --vcf "$OUT" --reference "$REF" --threads "$T" --all-contigs --mapq 5 \
            --mosaic --mosaic-af-min 0.05 --mosaic-include-germline

        # --mosaic                              detect rare, somatic and mosaic SVs (VAF <= 0.218 are flagged MOSAIC)
        # --mosaic-af-min 0.05                  minimum VAF for mosaic SVs to be output
        # --mosaic-include-germline             report germline SVs as well in mosaic mode
    done

    # one table with the SVs of all samples (one row per SV; FILTER is Sniffles's own, PASS = all its filters passed)
    # VAF = variant allele fraction, SUPPORT = supporting reads, DR/DV = reference/variant reads (FORMAT)
    SVTSV="$WF/sniffles_SVs.tsv"
    printf 'SAMPLE\tCHR\tPOS\tEND\tSVTYPE\tSVLEN\tAF\tSUPPORT\tDR\tDV\tFILTER\tMOSAIC\n' > "$SVTSV"
    for VCF in "$WF"/sniffles_results/*.vcf; do
        [[ -e "$VCF" ]] || continue
        S=$(basename "$VCF" .vcf | clean)
        awk -F'\t' -v OFS='\t' -v s="$S" '
            function v(x) { return x == "" ? "-" : x }
            /^#/ { next }
            { split("", info); n = split($8, kv, ";")
              for (i = 1; i <= n; i++) { q = index(kv[i], "="); if (q) info[substr(kv[i], 1, q - 1)] = substr(kv[i], q + 1); else info[kv[i]] = 1 }
              split("", fm); m = split($9, fk, ":"); split($10, fv, ":"); for (i = 1; i <= m; i++) fm[fk[i]] = fv[i]
              print s, $1, $2, v(info["END"]), v(info["SVTYPE"]), v(info["SVLEN"]), v(info["VAF"]), v(info["SUPPORT"]), v(fm["DR"]), v(fm["DV"]), v($7), ("MOSAIC" in info ? "yes" : "no") }' "$VCF"
    done | LC_ALL=C sort -t $'\t' -k1,1 -k2,2 -k3,3n >> "$SVTSV"
    echo "  SV table: $(basename "$SVTSV") ($(( $(wc -l < "$SVTSV") - 1 )) SVs)"
fi

echo "== done: $BATCH"
