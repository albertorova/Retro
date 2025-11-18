#!/usr/bin/env python3

import argparse
from pysam import VariantFile

def main():
    parser = argparse.ArgumentParser(description="Convert VCF to BED for Mosdepth")
    parser.add_argument("--vcf", required=True, help="Input VCF file")
    parser.add_argument("--out", required=True, help="Output BED file")
    parser.add_argument("--svtype", help="Optional SVTYPE filter (e.g., DEL, INS)")
    args = parser.parse_args()

    svType = args.svtype
    vcfFile = args.vcf
    bedFile = args.out

    with open(bedFile, "w") as bed, VariantFile(vcfFile) as vcf:
        for var in vcf.fetch():
            if svType and var.info.get("SVTYPE") != svType:
                continue
            bed.write(f"{var.chrom}\t{max(0, var.pos - 61)}\t{var.stop + 60}\t{var.id}\n")

if __name__ == "__main__":
    main()
