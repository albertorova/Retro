#!/bin/bash

# ===============================
# Script para corregir REF=N en VCF usando samtools y bcftools
# ===============================

# ---- Parámetros ----
vcf_in_gz="$1"         # 1: VCF comprimido de entrada
ref_fa="$2"            # 2: Genoma de referencia fasta
vcf_out="$3"           # 3: VCF de salida corregido

# ---- Comprobaciones ----
if [[ $# -ne 3 ]]; then
    echo "Uso: $0 <input.vcf.gz> <reference.fasta> <output.vcf>"
    exit 1
fi

# ---- Preparar salida ----
echo "[INFO] Procesando $vcf_in_gz ..."
bcftools view -h "$vcf_in_gz" > "$vcf_out"

# ---- Corregir variantes ----
bcftools view -H "$vcf_in_gz" | while IFS=$'\t' read -r chrom pos id ref alt qual filter info rest; do
    if [[ "$ref" == "N" ]]; then
        base=$(samtools faidx "$ref_fa" "${chrom}:${pos}-${pos}" | tail -n +2 | tr -d '\n' | tr 'a-z' 'A-Z')
        echo -e "${chrom}\t${pos}\t${id}\t${base}\t${alt}\t${qual}\t${filter}\t${info}" >> "$vcf_out"
    else
        echo -e "${chrom}\t${pos}\t${id}\t${ref}\t${alt}\t${qual}\t${filter}\t${info}" >> "$vcf_out"
    fi
done


