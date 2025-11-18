library(optparse)
library(data.table)
library(magrittr)
library(ggplot2)
library(patchwork)
library(stringi)

# Enrichment packages
library(GO.db)
library(AnnotationHub)
library(org.Hs.eg.db)
library(clusterProfiler)
library(topGO)
library(DOSE)

option_list = list(
  make_option("--genes", type = "character"),
  make_option("--samples", type = "character"),
  make_option("--plimit", type = "double")
)

opt = parse_args(OptionParser(option_list = option_list))

genes = readRDS(opt$genes)
geneNames = genes$annot.symbol %>% unique()
geneDt = bitr(geneNames, fromType = "SYMBOL",
              toType = c("REFSEQ", "ENSEMBL", "ENTREZID"),
              OrgDb = org.Hs.eg.db) %>% data.table()

p = opt$plimit

# GO enrichment
for (x in c("MF", "BP", "CC")) {
  name = paste0("ego", x)
  assign(name,
         enrichGO(
           gene = geneDt$ENSEMBL,
           OrgDb = org.Hs.eg.db,
           keyType = 'ENSEMBL',
           ont = x,
           pAdjustMethod = "BH",
           pvalueCutoff = p)
  )
  object = get(name)
  if (is.null(object)) {
    saveRDS(object, paste0(name, ".rds"))
    next()
  }
  object = setReadable(object, OrgDb = org.Hs.eg.db)
  saveRDS(object, paste0(name, ".rds"))
}

# DO enrichment
do <- enrichDO(gene          = geneDt$ENTREZID,
               ont           = "DO",
               pvalueCutoff  = p,
               pAdjustMethod = "BH",
               minGSSize     = 5,
               maxGSSize     = 500,
               readable      = TRUE)
saveRDS(do, "do.rds")

# NCG enrichment
ncg = enrichNCG(geneDt$ENTREZID %>% unique(),
                pvalueCutoff = p,
                readable = TRUE)
saveRDS(ncg, "ncg.rds")
