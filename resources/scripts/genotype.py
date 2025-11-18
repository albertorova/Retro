#!/usr/bin/env python3

import gzip, math, sys, traceback, argparse
from pysam import VariantFile

# Funciones (igual que antes)
def readCoverage(bedPath):
    result = {}
    with gzip.open(bedPath, "rt") as bed:
        for line in bed:
            chrom, pos, end, id, coverage = line.rstrip().split("\t")
            result[id] = float(coverage)
    return result

def probRatio(q1, q2):
    try:
        log = math.log10(q1 / q2)
        return log
    except ValueError:
        return 0

def binomSniffles(x, size, chance):
    return chance ** x * (1 - chance) ** (size - x)

def genotype(supportValue, coverageValue,
             chances=[0.05, 0.5, 0.95],
             genotypes=[0, 1, 2],
             maxNorm=250):
    genotypeValues = [(0, 0), (0, 1), (1, 1)]
    if supportValue > coverageValue:
        coverageValue = supportValue
    maxValue = max(supportValue, coverageValue)
    if maxValue > maxNorm:
        factorNorm = 250 / maxValue
        supportValue *= factorNorm
        coverageValue *= factorNorm
    probs = [binomSniffles(supportValue, coverageValue, chance)
             for chance in chances]
    probs = [(name, value) for name, value in zip(genotypes, probs)]
    probs.sort(key=lambda x: x[1], reverse=True)
    sumProbs = sum([x[1] for x in probs])
    probs = [(x[0], x[1] / sumProbs) for x in probs]
    q1 = probs[0][1]
    q2 = probs[1][1]
    qual = min(60, math.floor(-10 * probRatio(q2, q1)))
    geno = genotypeValues[probs[0][0]]
    return geno, qual

def isNumber(x):
    try:
        float(x)
        return True
    except:
        return False

# Main adaptado
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--coverage', required=True, help='Gzipped BED file with coverage')
    parser.add_argument('--vcf', required=True, help='Input VCF file')
    parser.add_argument('--outvcf', required=True, help='Output VCF file')
    parser.add_argument('--svtype', required=False, help='SV type to filter', default="")
    args = parser.parse_args()

    coverages = readCoverage(args.coverage)
    with VariantFile(args.vcf) as vcf, \
            VariantFile(args.outvcf, 'w', header=vcf.header) as out:
        samples = list(vcf.header.samples)
        for record in vcf.fetch():
            if args.svtype and args.svtype != record.info["SVTYPE"]:
                out.write(record)
                continue
            try:
                support = [record.samples[x]["DR"][1] for x in samples]
                genotypes = [genotype(float(sup), coverages[record.id]) if isNumber(sup) else ((None, None), None)
                             for sup in support]
                for i, (geno, qual) in enumerate(genotypes):
                    record.samples[i]["GT"] = geno
                    record.samples[i]["QV"] = str(qual)
            except:
                print(traceback.format_exc())
                sys.exit(f"Error while genotyping\n{record}")
            out.write(record)

if __name__ == "__main__":
    main()
