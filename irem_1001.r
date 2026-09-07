# GSE2509
list.files("/Users/lemannur/Downloads", pattern = "GSE2509", full.names = TRUE)
raw_dir <- "/Users/lemannur/Downloads/GSE2509_RAW"

list.files(raw_dir)
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("affy")
library(affy)
library(affy)

cel_files <- list.files(
  raw_dir,
  pattern = "\\.CEL\\.gz$",
  full.names = TRUE
)

cel_files
raw_data <- ReadAffy(filenames = cel_files)

raw_data
norm_data <- rma(raw_data)
norm_data
expr <- exprs(norm_data)

dim(expr)
expr[1:5, 1:6]
group <- factor(c(
  "SW480", "SW480", "SW480",
  "SW620", "SW620", "SW620"
))

group
sample_info <- data.frame(
  sample = colnames(expr),
  group = group
)

sample_info
pca <- prcomp(t(expr), scale. = FALSE)

pca_df <- data.frame(
  PC1 = pca$x[,1],
  PC2 = pca$x[,2],
  group = group,
  sample = colnames(expr)
)

library(ggplot2)

ggplot(pca_df, aes(PC1, PC2, color = group, label = sample)) +
  geom_point(size = 4) +
  geom_text(vjust = -0.8) +
  theme_classic()


var_explained <- (pca$sdev^2 / sum(pca$sdev^2)) * 100

ggplot(pca_df, aes(PC1, PC2, color = group)) +
  geom_point(size = 6) +
  theme_classic(base_size = 16) +
  labs(
    x = paste0("PC1 (", round(var_explained[1], 1), "%)"),
    y = paste0("PC2 (", round(var_explained[2], 1), "%)"),
    color = "Group"
  ) +
  theme(
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )
ggsave(
  "/Users/lemannur/Downloads/GSE2509_PCA.png",
  width = 8,
  height = 6,
  dpi = 300
)
library(limma)

design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

design
contrast <- makeContrasts(
  SW620_vs_SW480 = SW620 - SW480,
  levels = design
)

fit <- lmFit(expr, design)
fit2 <- contrasts.fit(fit, contrast)
fit2 <- eBayes(fit2)

deg <- topTable(
  fit2,
  coef = "SW620_vs_SW480",
  number = Inf,
  adjust.method = "BH"
)

head(deg)
if (!requireNamespace("hgu133a.db", quietly = TRUE))
  BiocManager::install("hgu133a.db")

library(hgu133a.db)
library(AnnotationDbi)

deg$ProbeID <- rownames(deg)

deg$GeneSymbol <- mapIds(
  hgu133a.db,
  keys = deg$ProbeID,
  column = "SYMBOL",
  keytype = "PROBEID",
  multiVals = "first"
)

head(deg[, c("ProbeID", "GeneSymbol", "logFC", "adj.P.Val")])
if (!requireNamespace("hgu133a.db", quietly = TRUE))
  BiocManager::install("hgu133a.db")

library(hgu133a.db)
library(AnnotationDbi)

deg$ProbeID <- rownames(deg)

deg$GeneSymbol <- mapIds(
  hgu133a.db,
  keys = deg$ProbeID,
  column = "SYMBOL",
  keytype = "PROBEID",
  multiVals = "first"
)

head(deg[, c("ProbeID", "GeneSymbol", "logFC", "adj.P.Val")])

sig_deg <- deg[
  deg$adj.P.Val < 0.05 & abs(deg$logFC) > 1,
]

sig_deg$Direction <- ifelse(
  sig_deg$logFC > 0,
  "Up_in_SW620",
  "Down_in_SW620"
)

table(sig_deg$Direction)
write.csv(
  sig_deg,
  "/Users/lemannur/Downloads/GSE2509_SW620_vs_SW480_DEGs.csv",
  row.names = FALSE
)
deg$Status <- "NS"
deg$Status[deg$adj.P.Val < 0.05 & deg$logFC > 1] <- "Up in SW620"
deg$Status[deg$adj.P.Val < 0.05 & deg$logFC < -1] <- "Down in SW620"

ggplot(deg, aes(x = logFC, y = -log10(adj.P.Val), color = Status)) +
  geom_point(alpha = 0.6, size = 1.5) +
  theme_classic(base_size = 15) +
  labs(
    x = "log2 Fold Change (SW620 / SW480)",
    y = "-log10 adjusted P-value",
    title = "SW620 vs SW480"
  )
ggsave(
  "/Users/lemannur/Downloads/GSE2509_SW620_vs_SW480_Volcano.png",
  width = 8,
  height = 7,
  dpi = 300
)

library(dplyr)

gene_deg <- deg %>%
  filter(!is.na(GeneSymbol)) %>%
  arrange(adj.P.Val) %>%
  distinct(GeneSymbol, .keep_all = TRUE)

top_up <- gene_deg %>%
  filter(adj.P.Val < 0.05, logFC > 1) %>%
  arrange(desc(logFC)) %>%
  head(20)

top_down <- gene_deg %>%
  filter(adj.P.Val < 0.05, logFC < -1) %>%
  arrange(logFC) %>%
  head(20)

top_up[, c("GeneSymbol", "logFC", "adj.P.Val")]
top_down[, c("GeneSymbol", "logFC", "adj.P.Val")]
library(pheatmap)

top40 <- rbind(top_up, top_down)

heat_expr <- expr[top40$ProbeID, ]
rownames(heat_expr) <- top40$GeneSymbol

colnames(heat_expr) <- c(
  "SW480_1", "SW480_2", "SW480_3",
  "SW620_1", "SW620_2", "SW620_3"
)

annotation_col <- data.frame(
  Group = c(rep("SW480", 3), rep("SW620", 3))
)
rownames(annotation_col) <- colnames(heat_expr)

pheatmap(
  heat_expr,
  scale = "row",
  annotation_col = annotation_col,
  cluster_cols = TRUE,
  cluster_rows = TRUE,
  fontsize_row = 9,
  main = "Top Differentially Expressed Genes"
)
png(
  "/Users/lemannur/Downloads/GSE2509_Top40_DEG_Heatmap.png",
  width = 3000,
  height = 2400,
  res = 300
)
# SYMBOL -> ENTREZ ID
up_entrez <- bitr(
  up_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

down_entrez <- bitr(
  down_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# KEGG
kegg_up <- enrichKEGG(
  gene = up_entrez$ENTREZID,
  organism = "hsa",
  pvalueCutoff = 0.05
)

kegg_down <- enrichKEGG(
  gene = down_entrez$ENTREZID,
  organism = "hsa",
  pvalueCutoff = 0.05
)

head(as.data.frame(kegg_up), 10)
head(as.data.frame(kegg_down), 10)
p_kegg_down <- dotplot(
  kegg_down,
  showCategory = 15,
  title = "KEGG Pathways Downregulated in SW620"
) +
  theme(axis.text.y = element_text(size = 10))

print(p_kegg_down)

ggsave(
  "/Users/lemannur/Downloads/GSE2509_KEGG_Down_SW620.png",
  plot = p_kegg_down,
  width = 10,
  height = 7,
  dpi = 300
)
# İlgilendiğimiz pathway'ler
pathways <- c(
  "Wnt signaling pathway",
  "Focal adhesion",
  "Integrin signaling",
  "Cadherin signaling",
  "Hippo signaling pathway"
)

kegg_df <- as.data.frame(kegg_down)

selected <- kegg_df[kegg_df$Description %in% pathways, ]

selected[, c("Description", "p.adjust", "Count")]
pathway_genes <- lapply(1:nrow(selected), function(i) {
  
  ids <- unlist(strsplit(selected$geneID[i], "/"))
  
  symbols <- mapIds(
    org.Hs.eg.db,
    keys = ids,
    column = "SYMBOL",
    keytype = "ENTREZID",
    multiVals = "first"
  )
  
  data.frame(
    Pathway = selected$Description[i],
    Gene = unname(symbols)
  )
})

pathway_genes <- do.call(rbind, pathway_genes)

pathway_genes
pathway_genes_fc <- merge(
  pathway_genes,
  gene_deg[, c("GeneSymbol", "logFC", "adj.P.Val")],
  by.x = "Gene",
  by.y = "GeneSymbol",
  all.x = TRUE
)

pathway_genes_fc <- pathway_genes_fc[
  order(pathway_genes_fc$Pathway, pathway_genes_fc$logFC),
]

pathway_genes_fc
write.csv(
  pathway_genes_fc,
  "/Users/lemannur/Downloads/GSE2509_Metastasis_Pathway_Genes.csv",
  row.names = FALSE
)
library(dplyr)
library(tidyr)
library(pheatmap)

# Pathway x Gene matrisi
pathway_matrix <- pathway_genes_fc %>%
  select(Pathway, Gene, logFC) %>%
  distinct() %>%
  pivot_wider(
    names_from = Gene,
    values_from = logFC,
    values_fill = 0
  )

mat <- as.data.frame(pathway_matrix)
rownames(mat) <- mat$Pathway
mat$Pathway <- NULL
mat <- as.matrix(mat)

pheatmap(
  mat,
  cluster_rows = FALSE,
  cluster_cols = TRUE,
  main = "Metastasis-Associated Pathway Gene Changes",
  angle_col = 45,
  fontsize_col = 8
)
png(
  "/Users/lemannur/Downloads/GSE2509_Metastasis_Pathway_Heatmap.png",
  width = 4000,
  height = 1800,
  res = 300
)



pheatmap(
  heat_expr,
  scale = "row",
  annotation_col = annotation_col,
  cluster_cols = TRUE,
  cluster_rows = TRUE,
  fontsize_row = 9,
  main = "Top Differentially Expressed Genes"
)
library(org.Hs.eg.db)
library(clusterProfiler)

up_genes <- unique(na.omit(
  sig_deg$GeneSymbol[sig_deg$Direction == "Up_in_SW620"]
))

down_genes <- unique(na.omit(
  sig_deg$GeneSymbol[sig_deg$Direction == "Down_in_SW620"]
))

length(up_genes)
length(down_genes)

ego_up <- enrichGO(
  gene          = up_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

head(as.data.frame(ego_up), 10)

ego_down <- enrichGO(
  gene          = down_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

head(as.data.frame(ego_down), 10)

library(enrichplot)

dotplot(
  ego_down,
  showCategory = 15,
  title = "GO Biological Processes Downregulated in SW620"
) +
  theme(axis.text.y = element_text(size = 10))
ggsave(
  "/Users/lemannur/Downloads/GSE2509_GO_Down_SW620.png",
  width = 10,
  height = 7,
  dpi = 300
)
p_go_up <- dotplot(
  ego_up,
  showCategory = 15,
  title = "GO Biological Processes Upregulated in SW620"
) +
  theme(axis.text.y = element_text(size = 10))

print(p_go_up)
ggsave(
  "/Users/lemannur/Downloads/GSE2509_GO_Up_SW620.png",
  plot = p_go_up,
  width = 10,
  height = 7,
  dpi = 300
)



dev.off()
if (!requireNamespace("msigdbr", quietly = TRUE))
  install.packages("msigdbr")

library(msigdbr)
library(dplyr)

hallmark <- msigdbr(
  species = "Homo sapiens",
  collection = "H"
)

prolif_sets <- hallmark %>%
  filter(gs_name %in% c(
    "HALLMARK_E2F_TARGETS",
    "HALLMARK_G2M_CHECKPOINT"
  ))

table(prolif_sets$gs_name)
# Probe -> Gene Symbol
probe_symbols <- mapIds(
  hgu133a.db,
  keys = rownames(expr),
  column = "SYMBOL",
  keytype = "PROBEID",
  multiVals = "first"
)

expr_gene <- data.frame(
  Gene = probe_symbols,
  expr,
  check.names = FALSE
) %>%
  filter(!is.na(Gene)) %>%
  group_by(Gene) %>%
  summarise(across(where(is.numeric), mean))

rownames(expr_gene) <- expr_gene$Gene
expr_gene$Gene <- NULL
expr_gene <- as.matrix(expr_gene)
scores <- sapply(
  c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"),
  function(set) {
    
    genes <- prolif_sets$gene_symbol[
      prolif_sets$gs_name == set
    ]
    
    genes <- intersect(genes, rownames(expr_gene))
    
    colMeans(expr_gene[genes, , drop = FALSE])
  }
)

scores <- as.data.frame(scores)

scores$Group <- c(
  rep("SW480", 3),
  rep("SW620", 3)
)

scores
dim(expr_gene)

length(intersect(
  prolif_sets$gene_symbol,
  rownames(expr_gene)
))

head(rownames(expr_gene))
head(prolif_sets$gene_symbol)
# Probe -> Symbol
probe_symbols <- mapIds(
  hgu133a.db,
  keys = rownames(expr),
  column = "SYMBOL",
  keytype = "PROBEID",
  multiVals = "first"
)

# Expression + gene symbol
tmp <- data.frame(
  Gene = unname(probe_symbols),
  expr,
  check.names = FALSE
)

tmp <- tmp[!is.na(tmp$Gene), ]

# Aynı gene ait probe'ların ortalaması
expr_gene <- aggregate(
  tmp[, -1],
  by = list(Gene = tmp$Gene),
  FUN = mean
)

rownames(expr_gene) <- expr_gene$Gene
expr_gene$Gene <- NULL
expr_gene <- as.matrix(expr_gene)

dim(expr_gene)
length(intersect(prolif_sets$gene_symbol, rownames(expr_gene)))
scores <- sapply(
  c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"),
  function(set) {
    
    genes <- prolif_sets$gene_symbol[
      prolif_sets$gs_name == set
    ]
    
    genes <- intersect(genes, rownames(expr_gene))
    
    colMeans(expr_gene[genes, , drop = FALSE])
  }
)

scores <- as.data.frame(scores)

scores$Group <- c(
  rep("SW480", 3),
  rep("SW620", 3)
)

scores
# İstatistik
t.test(HALLMARK_E2F_TARGETS ~ Group, data = scores)
t.test(HALLMARK_G2M_CHECKPOINT ~ Group, data = scores)
library(tidyr)
library(ggplot2)

scores_long <- scores %>%
  tibble::rownames_to_column("Sample") %>%
  pivot_longer(
    cols = c(HALLMARK_E2F_TARGETS, HALLMARK_G2M_CHECKPOINT),
    names_to = "Signature",
    values_to = "Score"
  )

scores_long$Signature <- recode(
  scores_long$Signature,
  HALLMARK_E2F_TARGETS = "E2F Targets",
  HALLMARK_G2M_CHECKPOINT = "G2M Checkpoint"
)

p_prolif <- ggplot(scores_long, aes(x = Group, y = Score, shape = Group)) +
  geom_jitter(width = 0.08, size = 4) +
  stat_summary(fun = mean, geom = "crossbar",
               width = 0.4, linewidth = 0.6) +
  facet_wrap(~Signature, scales = "free_y") +
  theme_classic(base_size = 15) +
  labs(
    title = "Proliferation Signatures",
    x = NULL,
    y = "Mean Hallmark Gene Expression Score"
  ) +
  theme(legend.position = "none")

print(p_prolif)
ggsave(
  "/Users/lemannur/Downloads/GSE2509_Proliferation_Scores.png",
  plot = p_prolif,
  width = 8,
  height = 5,
  dpi = 300
)
# Gene-level ranked list
rank_df <- gene_deg %>%
  filter(!is.na(GeneSymbol), !is.na(t)) %>%
  arrange(desc(t))

gene_list <- rank_df$t
names(gene_list) <- rank_df$GeneSymbol
gene_list <- sort(gene_list, decreasing = TRUE)

# Hallmark gene sets
hallmark_list <- split(
  hallmark$gene_symbol,
  hallmark$gs_name
)

# GSEA
gsea <- GSEA(
  geneList = gene_list,
  TERM2GENE = prolif_sets[, c("gs_name", "gene_symbol")],
  pvalueCutoff = 1,
  verbose = FALSE
)

as.data.frame(gsea)[, c(
  "Description", "NES", "pvalue", "p.adjust"
)]
library(enrichplot)

p_e2f <- gseaplot2(
  gsea,
  geneSetID = "HALLMARK_E2F_TARGETS",
  title = "E2F Targets Enrichment: SW620 vs SW480",
  pvalue_table = TRUE
)

print(p_e2f)
ggsave(
  "/Users/lemannur/Downloads/GSE2509_E2F_GSEA.png",
  plot = p_e2f,
  width = 9,
  height = 6,
  dpi = 300
)


