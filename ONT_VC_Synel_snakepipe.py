import os
import glob
from snakemake.exceptions import WorkflowError

shell.executable("/bin/bash")
shell.prefix("set -eo pipefail; ")  # avoid -u: micromamba/conda activation scripts may not be nounset-safe

# =============================================================================
# Snakefile for ONT_VC_Synel workflow
#
# Steps:
#   1. qc      -> nanoQC on each FASTQ
#   2. map     -> minimap2 + samtools sort/index + coverage_summary.tsv
#   3. clair3  -> small variant calling with Clair3
#   4. breseq  -> small variant calling with breseq (maps FASTQs directly)
#   5. tsv     -> Clair3 TSV, breseq VCF-style TSV, and merged annotated TSV
#   6. sv      -> structural variant calling with Sniffles2 (mosaic mode) + TSV
# =============================================================================

BASE_DIR = config.get("base_dir", workflow.basedir)
ENVS = config.get("envs_dir", "/home/fernando/envs")

REF = config.get("ref", os.path.join(BASE_DIR, "ref_ONT", "GCF_000012525.1_ASM1252v1_genomic.fna"))
GBK = config.get("gbk", os.path.join(BASE_DIR, "ref_ONT", "GCF_000012525.1_ASM1252v1_genomic.gbk"))
CLAIR3_MODEL = config.get(
    "clair3_model",
    os.path.join(BASE_DIR, "r1041_e82_400bps_sup_v430_bacteria_finetuned"),
)
CLAIR3_VCF = "merge_output.vcf.gz"

MIN_AF = float(config.get("min_af", 0.2))
AF_TAG = f"{int(MIN_AF * 100 + 0.5):03d}"
WINDOW = int(config.get("window", 15))
MAX_THREADS = int(config.get("threads", 36))


def resolve_batch(batch_arg):
    if not batch_arg:
        if os.path.isdir("FASTQ"):
            return os.path.realpath(".")
        raise WorkflowError(
            "Please specify a batch folder via --config batch=<BATCH_FOLDER> "
            "(e.g. snakemake -c 36 --use-conda --config batch=ONT_n2_262704)."
        )
    cleaned = str(batch_arg).rstrip("/")
    if os.path.isdir(cleaned):
        wf = os.path.realpath(cleaned)
    else:
        wf = os.path.realpath(os.path.join(BASE_DIR, cleaned))
    if not os.path.isdir(wf):
        raise WorkflowError(f"Batch folder not found: {batch_arg}")
    return wf


WF = resolve_batch(config.get("batch", ""))


def get_samples(batch_dir):
    fastqs = sorted(glob.glob(os.path.join(batch_dir, "FASTQ", "*.fastq.gz")))
    if not fastqs:
        raise WorkflowError(f"No FASTQ files found in {batch_dir}/FASTQ")
    return [os.path.basename(f)[:-len(".fastq.gz")] for f in fastqs]


SAMPLES = get_samples(WF)
HAS_GBK = os.path.isfile(GBK) and os.path.getsize(GBK) > 0


# =============================================================================
# Target rules (full pipeline + per-step shortcuts matching the .sh script)
# =============================================================================

rule all:
    input:
        expand(f"{WF}/QC/{{sample}}_QC", sample=SAMPLES),
        f"{WF}/alignment/coverage_summary.tsv",
        f"{WF}/clair3_variants_complete.tsv",
        f"{WF}/breseq_variants_{AF_TAG}.tsv",
        f"{WF}/small_variants_merged_{AF_TAG}.tsv",
        f"{WF}/sniffles_SVs.tsv",


rule qc:
    input:
        expand(f"{WF}/QC/{{sample}}_QC", sample=SAMPLES),


rule map:
    input:
        f"{WF}/alignment/coverage_summary.tsv",


rule clair3:
    input:
        expand(f"{WF}/clair3_results/{{sample}}/{CLAIR3_VCF}", sample=SAMPLES),


rule breseq:
    input:
        expand(f"{WF}/breseq_results/{{sample}}/output/output.gd", sample=SAMPLES),


rule tsv:
    input:
        f"{WF}/clair3_variants_complete.tsv",
        f"{WF}/breseq_variants_{AF_TAG}.tsv",
        f"{WF}/small_variants_merged_{AF_TAG}.tsv",


rule sv:
    input:
        f"{WF}/sniffles_SVs.tsv",


# =============================================================================
# 0. Reference indexing
# =============================================================================

rule faidx_ref:
    input:
        ref=REF,
    output:
        fai=f"{REF}.fai",
    params:
        samtools_bin=f"{ENVS}/samtools/bin",
    conda:
        f"{ENVS}/minimap2"
    shell:
        """
        command -v samtools >/dev/null || export PATH="{params.samtools_bin}:$PATH"
        samtools faidx {input.ref}
        """


# =============================================================================
# 1. QC (nanoQC)
# =============================================================================

rule run_nanoqc:
    input:
        fastq="{batch}/FASTQ/{sample}.fastq.gz",
    output:
        outdir=directory("{batch}/QC/{sample}_QC"),
    conda:
        f"{ENVS}/nanoqc"
    shell:
        """
        rm -rf -- {output.outdir}
        mkdir -p {output.outdir}
        nanoQC -o {output.outdir} {input.fastq}
        """


# =============================================================================
# 2. Mapping (minimap2 + samtools sort/index + coverage summary)
# =============================================================================

rule map_reads:
    input:
        fastq="{batch}/FASTQ/{sample}.fastq.gz",
        ref=REF,
        fai=f"{REF}.fai",
    output:
        bam="{batch}/alignment/{sample}.sorted.bam",
        bai="{batch}/alignment/{sample}.sorted.bam.bai",
    params:
        samtools_bin=f"{ENVS}/samtools/bin",
    threads: MAX_THREADS
    conda:
        f"{ENVS}/minimap2"
    shell:
        """
        command -v samtools >/dev/null || export PATH="{params.samtools_bin}:$PATH"
        mkdir -p $(dirname {output.bam})
        minimap2 -ax map-ont -t {threads} {input.ref} {input.fastq} \
            | samtools sort -@ {threads} -o {output.bam}
        samtools index -@ {threads} {output.bam}
        """


rule coverage_summary:
    input:
        bams=lambda wc: expand("{batch}/alignment/{sample}.sorted.bam", batch=wc.batch, sample=get_samples(wc.batch)),
        bais=lambda wc: expand("{batch}/alignment/{sample}.sorted.bam.bai", batch=wc.batch, sample=get_samples(wc.batch)),
    output:
        cov="{batch}/alignment/coverage_summary.tsv",
    params:
        samtools_bin=f"{ENVS}/samtools/bin",
    conda:
        f"{ENVS}/minimap2"
    shell:
        """
        command -v samtools >/dev/null || export PATH="{params.samtools_bin}:$PATH"
        printf 'sample\trname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n' > {output.cov}
        for BAM in {input.bams}; do
            S=$(basename "$BAM" .sorted.bam)
            samtools coverage "$BAM" | tail -n +2 | S="$S" awk 'BEGIN{{FS=OFS="\t"}} {{print ENVIRON["S"], $0}}' >> {output.cov}
        done
        """


# =============================================================================
# 3. Clair3 small variant calling
# =============================================================================

rule run_clair3:
    input:
        bam="{batch}/alignment/{sample}.sorted.bam",
        bai="{batch}/alignment/{sample}.sorted.bam.bai",
        ref=REF,
        fai=f"{REF}.fai",
    output:
        vcf=f"{{batch}}/clair3_results/{{sample}}/{CLAIR3_VCF}",
    params:
        outdir="{batch}/clair3_results/{sample}",
        model=CLAIR3_MODEL,
    threads: MAX_THREADS
    conda:
        f"{ENVS}/clair3"
    shell:
        """
        rm -rf -- {params.outdir}
        mkdir -p {params.outdir}
        run_clair3.sh \
            --bam_fn={input.bam} \
            --ref_fn={input.ref} \
            --output={params.outdir} \
            --threads={threads} \
            --model_path={params.model} \
            --platform=ont \
            --include_all_ctgs \
            --remove_intermediate_dir \
            --snp_min_af=0.0001 \
            --indel_min_af=0.0001 \
            --qual=5 \
            --no_phasing_for_fa
        """


# =============================================================================
# 4. breseq small variant calling
# =============================================================================

rule run_breseq:
    input:
        fastq="{batch}/FASTQ/{sample}.fastq.gz",
        ref=GBK if HAS_GBK else REF,
    output:
        gd="{batch}/breseq_results/{sample}/output/output.gd",
    params:
        outdir="{batch}/breseq_results/{sample}",
    threads: MAX_THREADS
    conda:
        f"{ENVS}/breseq"
    shell:
        """
        rm -rf -- {params.outdir}
        breseq -j {threads} --polymorphism-prediction -r {input.ref} -n {wildcards.sample} -o {params.outdir} {input.fastq}
        """


# =============================================================================
# 5. Variant tables (Clair3 TSV, breseq VCF-style TSV, and merged annotated TSV)
# =============================================================================

rule clair3_variants_tsv:
    input:
        vcfs=lambda wc: expand(
            f"{{batch}}/clair3_results/{{sample}}/{CLAIR3_VCF}",
            batch=wc.batch,
            sample=get_samples(wc.batch),
        ),
    output:
        tsv="{batch}/clair3_variants_complete.tsv",
    conda:
        f"{ENVS}/bcftools"
    shell:
        """
        printf 'SAMPLE\tCHR\tPOS\tREF\tALT\tGT\tGQ\tDP\tAF\n' > {output.tsv}
        for VCF in {input.vcfs}; do
            S=$(basename "$(dirname "$VCF")" | sed 's/_\([0-9]\+\)_\1\(_\|$\)/_\1\2/')
            bcftools view -f PASS "$VCF" \
                | bcftools query -f "${{S}}\t%CHROM\t%POS\t%REF\t%ALT\t[%GT]\t[%GQ]\t[%DP]\t[%AF]\n" \
                | sed 's:\([0-9]\)/\([0-9]\):\1|\2:' >> {output.tsv}
        done
        """


rule breseq_variants_tsv:
    input:
        gds=lambda wc: expand(
            "{batch}/breseq_results/{sample}/output/output.gd",
            batch=wc.batch,
            sample=get_samples(wc.batch),
        ),
        ref=REF,
    output:
        tsv=f"{{batch}}/breseq_variants_{AF_TAG}.tsv",
    params:
        min_af=MIN_AF,
    shell:
        """
        printf 'SAMPLE\tCHR\tPOS\tREF\tALT\tTYPE\tAF\n' > {output.tsv}
        for GD in {input.gds}; do
            S=$(basename "$(dirname "$(dirname "$GD")")" | sed 's/_\([0-9]\+\)_\1\(_\|$\)/_\1\2/')
            awk -F'\t' -v OFS='\t' -v s="$S" -v m="{params.min_af}" '
                function fetch(c, a, b,   out, i, x, y, l, st, en) {{
                    if (!(c in lw) || a < 1) return ""
                    out = ""; x = int((a - 1) / lw[c]) + 1; y = int((b - 1) / lw[c]) + 1
                    for (i = x; i <= y; i++) {{
                        l = ln[c, i]; st = (i == x) ? (a - 1) % lw[c] + 1 : 1; en = (i == y) ? (b - 1) % lw[c] + 1 : lw[c]
                        out = out substr(l, st, en - st + 1) }}
                    return toupper(out)
                }}
                NR == FNR {{
                    if ($0 ~ /^>/) {{ nm = substr($0, 2); sub(/[ \t].*/, "", nm); sub(/\.[0-9]+$/, "", nm); next }}
                    nl[nm]++; ln[nm, nl[nm]] = $0; if (!(nm in lw)) lw[nm] = length($0)
                    next }}
                $1 ~ /^(SNP|SUB|DEL|INS)$/ {{
                    f = 1; for (i = 1; i <= NF; i++) if ($i ~ /^frequency=/) f = substr($i, 11) + 0
                    if (f < m) next
                    c = $4; p = $5 + 0
                    if ($1 == "SNP")      {{ ref = fetch(c, p, p);          alt = $6 }}
                    else if ($1 == "SUB") {{ ref = fetch(c, p, p + $6 - 1); alt = $7 }}
                    else if ($1 == "DEL") {{ p = p - 1; ref = fetch(c, p, p + $6); alt = substr(ref, 1, 1) }}
                    else                  {{ ref = fetch(c, p, p);          alt = ref $6 }}
                    if (ref == "") {{ ref = "NA"; alt = "NA"; bad++ }}
                    print s, c, p, ref, alt, $1, sprintf("%.3f", f) }}
                END {{ if (bad) print "  WARNING: " bad " breseq call(s) of " s " without reference base (contig not found in the FASTA, or POS 1)" > "/dev/stderr" }}
            ' {input.ref} "$GD" >> {output.tsv}
        done
        """


rule merge_small_variants:
    input:
        clair3_tsv="{batch}/clair3_variants_complete.tsv",
        breseq_tsv=f"{{batch}}/breseq_variants_{AF_TAG}.tsv",
        gbk=GBK if HAS_GBK else [],
    output:
        merged=f"{{batch}}/small_variants_merged_{AF_TAG}.tsv",
    params:
        window=WINDOW,
        has_gbk=1 if HAS_GBK else 0,
    shell:
        """
        FEAT="$(mktemp)"
        trap 'rm -f "$FEAT"' EXIT

        if [[ "{params.has_gbk}" -eq 1 ]]; then
            awk '
                function finish(   loc, n, a, i, s, e) {{
                    gsub(/"/, "", gene); gsub(/"/, "", tag); gsub(/"/, "", prod)
                    if (ftype == "gene") {{
                        if (tag != "") gname[tag] = gene
                    }} else if (ftype ~ /^(CDS|tRNA|rRNA|tmRNA|ncRNA|misc_RNA)$/) {{
                        loc = floc; gsub(/[^0-9]+/, " ", loc); n = split(loc, a, " "); s = a[1] + 0; e = s
                        for (i = 2; i <= n; i++) {{ if (a[i] + 0 < s) s = a[i] + 0; if (a[i] + 0 > e) e = a[i] + 0 }}
                        nr++; rc[nr] = contig; rs[nr] = s; re[nr] = e; rtp[nr] = ftype; rg[nr] = gene; rt[nr] = tag; rp[nr] = prod
                    }}
                    ftype = ""; floc = ""; gene = ""; tag = ""; prod = ""; cur = ""
                }}
                BEGIN {{ sp = sprintf("%21s", "") }}
                /^LOCUS/                {{ finish(); contig = $2; infeat = 0; next }}
                /^FEATURES/             {{ infeat = 1; next }}
                /^(ORIGIN|CONTIG|\/\/)/ {{ finish(); infeat = 0; next }}
                !infeat                 {{ next }}
                substr($0, 1, 5) == "     " && substr($0, 6, 1) != " " {{ finish(); ftype = $1; floc = $2; cur = "loc"; next }}
                substr($0, 1, 21) == sp && substr($0, 22, 1) == "/" {{
                    q = substr($0, 22); name = q; sub(/=.*/, "", name); val = ""
                    if (index(q, "=")) {{ val = q; sub(/^[^=]*=/, "", val) }}
                    cur = (name == "/gene") ? "gene" : (name == "/locus_tag") ? "tag" : (name == "/product") ? "prod" : "other"
                    if (cur == "gene") gene = val; else if (cur == "tag") tag = val; else if (cur == "prod") prod = val
                    next }}
                {{ t = $0; sub(/^ +/, "", t)
                  if (cur == "loc") floc = floc t
                  else if (cur == "gene") gene = gene " " t
                  else if (cur == "tag") tag = tag " " t
                  else if (cur == "prod") prod = prod " " t }}
                END {{ for (i = 1; i <= nr; i++) {{
                        g = rg[i]
                        if (g == "" && (rt[i] in gname)) g = gname[rt[i]]
                        print rc[i] "\t" rs[i] "\t" re[i] "\t" rtp[i] "\t" (g == "" ? "-" : g) "\t" (rt[i] == "" ? "-" : rt[i]) "\t" (rp[i] == "" ? "-" : rp[i]) }} }}
            ' {input.gbk} > "$FEAT"
        fi

        printf 'SAMPLE\tCONTIG\tPOS\tREF\tALT\tTYPE\tCLAIR3_AF\tBRESEQ_AF\tCALLED_BY\tEVENT\tEVENT_CALLED_BY\tGENE\tLOCUS_TAG\tPRODUCT\n' > {output.merged}
        awk -F'\t' -v OFS='\t' '
            function short(x) {{ return length(x) > 30 ? substr(x, 1, 10) ".." length(x) "bp" : x }}
            function vtype(r, a,   lr, la) {{
                lr = length(r); la = length(a)
                if (lr == 1 && la == 1) return "SNP"
                if (lr == la) return "SUB"
                if (lr == 1) return "INS"
                if (la == 1) return "DEL"
                return "COMPLEX"
            }}
            function add(s, c, p, r, a, tool, af,   k, n) {{
                k = s SUBSEP c SUBSEP p SUBSEP r SUBSEP a
                if (!(k in idx)) {{ idx[k] = ++nr; rs[nr] = s; rc[nr] = c; rp[nr] = p; rr[nr] = r; ra[nr] = a; re[nr] = p + length(r) - 1; ca[nr] = "-"; ba[nr] = "-" }}
                n = idx[k]
                if (tool == "clair3") ca[n] = sprintf("%.3f", af); else ba[n] = sprintf("%.3f", af)
            }}
            function annot(c, a, b,   i, g, t, p) {{
                if (nf == 0) {{ AG = "-"; AT = "-"; AP = "-"; return }}
                g = ""; t = ""; p = ""
                for (i = 1; i <= nf; i++) if (fc[i] == c && fs[i] <= b && fe[i] >= a) {{
                    g = g (g == "" ? "" : ";") fg[i]; t = t (t == "" ? "" : ";") ft[i]; p = p (p == "" ? "" : ";") fp[i] }}
                if (g == "") {{ g = "intergenic"; t = "intergenic"; p = "-" }}
                AG = g; AT = t; AP = p
            }}
            FILENAME == ARGV[1] {{ nf++; fc[nf] = $1; fs[nf] = $2 + 0; fe[nf] = $3 + 0; fg[nf] = $5; ft[nf] = $6; fp[nf] = $7; next }}
            FILENAME == ARGV[2] {{
                if (FNR == 1) next
                c = $2; sub(/\.[0-9]+$/, "", c); add($1, c, $3 + 0, $4, $5, "clair3", $9 + 0); next }}
            FILENAME == ARGV[3] {{
                if (FNR == 1) next
                add($1, $2, $3 + 0, $4, $5, "breseq", $7 + 0) }}
            END {{ for (i = 1; i <= nr; i++) {{ annot(rc[i], rp[i], re[i]); print rs[i], rc[i], rp[i], re[i], short(rr[i]), short(ra[i]), vtype(rr[i], ra[i]), ca[i], ba[i], AG, AT, AP }} }}
        ' "$FEAT" {input.clair3_tsv} {input.breseq_tsv} \
        | LC_ALL=C sort -t $'\t' -k1,1 -k2,2 -k3,3n -k5,5 -k6,6 \
        | awk -F'\t' -v OFS='\t' -v w="{params.window}" '
            function flush(   i, sup) {{
                if (n == 0) return
                sup = (anyc && anyb) ? "both" : (anyc ? "clair3" : "breseq")
                for (i = 1; i <= n; i++) print pre[i], "E" ev, sup, post[i]
                n = 0; anyc = 0; anyb = 0
            }}
            {{ if (!(n > 0 && $1 == s && $2 == c && $3 - mx <= w)) {{ flush(); ev++; s = $1; c = $2; mx = $4 + 0 }}
              if ($4 + 0 > mx) mx = $4 + 0
              cb = ($8 != "-" && $9 != "-") ? "both" : ($8 != "-" ? "clair3" : "breseq")
              if ($8 != "-") anyc = 1; if ($9 != "-") anyb = 1
              n++; pre[n] = $1 OFS $2 OFS $3 OFS $5 OFS $6 OFS $7 OFS $8 OFS $9 OFS cb; post[n] = $10 OFS $11 OFS $12 }}
            END {{ flush() }}
        ' >> {output.merged}
        """


# =============================================================================
# 6. Sniffles2 structural variants (mosaic mode) + TSV summary
# =============================================================================

rule run_sniffles:
    input:
        bam="{batch}/alignment/{sample}.sorted.bam",
        bai="{batch}/alignment/{sample}.sorted.bam.bai",
        ref=REF,
    output:
        vcf="{batch}/sniffles_results/{sample}.vcf",
    threads: MAX_THREADS
    conda:
        f"{ENVS}/sniffles2"
    shell:
        """
        mkdir -p $(dirname {output.vcf})
        rm -f -- {output.vcf}
        sniffles \
            --input {input.bam} \
            --vcf {output.vcf} \
            --reference {input.ref} \
            --threads {threads} \
            --all-contigs \
            --mapq 5 \
            --mosaic \
            --mosaic-af-min 0.05 \
            --mosaic-include-germline
        """


rule sniffles_sv_tsv:
    input:
        vcfs=lambda wc: expand(
            "{batch}/sniffles_results/{sample}.vcf",
            batch=wc.batch,
            sample=get_samples(wc.batch),
        ),
    output:
        tsv="{batch}/sniffles_SVs.tsv",
    shell:
        """
        printf 'SAMPLE\tCHR\tPOS\tEND\tSVTYPE\tSVLEN\tAF\tSUPPORT\tDR\tDV\tFILTER\tMOSAIC\n' > {output.tsv}
        for VCF in {input.vcfs}; do
            S=$(basename "$VCF" .vcf | sed 's/_\([0-9]\+\)_\1\(_\|$\)/_\1\2/')
            awk -F'\t' -v OFS='\t' -v s="$S" '
                function v(x) {{ return x == "" ? "-" : x }}
                /^#/ {{ next }}
                {{ split("", info); n = split($8, kv, ";")
                  for (i = 1; i <= n; i++) {{ q = index(kv[i], "="); if (q) info[substr(kv[i], 1, q - 1)] = substr(kv[i], q + 1); else info[kv[i]] = 1 }}
                  split("", fm); m = split($9, fk, ":"); split($10, fv, ":"); for (i = 1; i <= m; i++) fm[fk[i]] = fv[i]
                  print s, $1, $2, v(info["END"]), v(info["SVTYPE"]), v(info["SVLEN"]), v(info["VAF"]), v(info["SUPPORT"]), v(fm["DR"]), v(fm["DV"]), v($7), ("MOSAIC" in info ? "yes" : "no") }}
            ' "$VCF"
        done | LC_ALL=C sort -t $'\t' -k1,1 -k2,2 -k3,3n >> {output.tsv}
        """