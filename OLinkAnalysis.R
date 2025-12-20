library(readxl)
install.packages("OlinkAnalyze")
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("limma")
library(OlinkAnalyze)
library(ggplot2)
library(limma)
library(dplyr)
library(stringr)
library(tidyr)
library(tibble)
library(pheatmap)

#Import Olink Dataset----
excel_sheets("/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/organized olink.xlsx")
Olink_data <-  read_excel("/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/organized olink.xlsx",
                 sheet = "Sheet1")
# Develop Metadata Based on SampleID----

olink_meta <- Olink_data %>%
  mutate(
    # Extract first token
    Sample_raw = str_extract(SampleID, "^[^ ]+"),

    # Define Sample: if Control, label as Control
    Sample = if_else(
      str_detect(Sample_raw, regex("^sample$", ignore_case = TRUE)),
      "Control",
      Sample_raw
    ),

    # Time: D followed by digits
    Time = str_extract(SampleID, "D\\d+"),

    # Stimulation
    Stimulation = case_when(
      str_detect(SampleID, "\\bRGD\\b") ~ "RGD",
      str_detect(SampleID, "\\bE\\b")   ~ "E",
      TRUE ~ NA_character_
    ),

    # Treatment
    Treatment = case_when(
      str_detect(SampleID, "\\+/-T") ~ "+/-T",
      str_detect(SampleID, "\\+\\+T") ~ "++T",
      str_detect(SampleID, "--T") ~ "--T",
      str_detect(SampleID, "\\+T") ~ "+T",
      str_detect(SampleID, "-T") ~ "-T",
      TRUE ~ NA_character_
    )
  ) %>%
  select(-Sample_raw)


#Subset Required Samples-L115,L115, NHLF7 ----
selected_samples <- c("L115", "NHLF7", "L116")

olink_meta_sub <- olink_meta %>%
  filter(Sample %in% selected_samples)


olink_meta_sub %>% filter(is.na(Time))
unique(olink_meta_sub$Time)
unique(olink_meta_sub$Stimulation)
unique(olink_meta_sub$Sample)
unique(olink_meta_sub$Treatment)
unique(olink_meta_sub$Assay)
olink_meta_sub %>%
  filter(is.na(Treatment))

# Suebset RGD----

olink_RGD <- olink_meta_sub %>% filter(Stimulation == "RGD")

unique(olink_RGD$Time)
unique(olink_RGD$Stimulation)
unique(olink_RGD$Sample)
unique(olink_RGD$Treatment)
unique(olink_RGD$Assay)


meta_RGD <- olink_RGD %>%
  distinct(SampleID, Sample, Time, Treatment) %>%
  mutate(

    Time = factor(Time, levels = c("D1","D6","D11","D16","D21")),

    TGF_cond = case_when(

      #D1 baseline
      Time == "D1" ~ "Baseline",

      #Early TGF effect (D6/D11)
      Time %in% c("D6","D11") & Treatment == "+T"  ~ "Early_TGF",
      Time %in% c("D6","D11") & Treatment == "-T"  ~ "Early_NoTGF",

      #Late continuous TGF
      Time %in% c("D16","D21") & Treatment == "++T"  ~ "TGF_D1_21",

      #Late never TGF
      Time %in% c("D16","D21") & Treatment == "--T"  ~ "NoTGF",

      #Late stop condition
      Time %in% c("D16","D21") & Treatment == "+/-T" ~ "TGF_D1_11",

      TRUE ~ NA_character_
    ),

    TGF_cond = factor(
      TGF_cond,
      levels = c("Baseline","Early_NoTGF","Early_TGF",
                 "NoTGF","TGF_D1_21","TGF_D1_11")
    )
  )


table(meta_RGD$Time, meta_RGD$TGF_cond)


# RGD: proteins x samples
expr_RGD <- olink_RGD %>%
  select(Assay, SampleID, NPX) %>%
  distinct() %>%
  pivot_wider(names_from = SampleID, values_from = NPX) %>%
  column_to_rownames("Assay") %>%
  as.matrix()

# Reorder columns to match meta
expr_RGD <- expr_RGD[, meta_RGD$SampleID]

# Remove D1 (basline) for time based modeling
meta_RGD_TGF <- meta_RGD %>%
  filter(Time != "D1") %>%
  droplevels()
expr_RGD_TGF <- expr_RGD[, meta_RGD_TGF$SampleID]
table(meta_RGD_TGF$Time, meta_RGD_TGF$TGF_cond)

meta_RGD_TGF <- meta_RGD_TGF %>%
  mutate(
    Group = interaction(Time, TGF_cond, sep = "_", drop = TRUE)
  )

table(meta_RGD_TGF$Group)

design_RGD <- model.matrix(~ 0 + Group, data = meta_RGD_TGF) #0 Removes the Intercept term
colnames(design_RGD)
design_RGD

# Fit Limma model----
# Run the DE test while accounting for each donor’s baseline biology
#Since samples are not independent: Estimate within-donor correlation
corfit_RGD <- duplicateCorrelation(expr_RGD_TGF, design_RGD,
                                 block = meta_RGD_TGF$Sample)

#NPX_ij = Group_mean_j + Donor_effect_i + error
#i = donor 
#j = group (D6_TGF, D6_NoTGF, etc)
fit_RGD <- lmFit(expr_RGD_TGF, design_RGD,
               block = meta_RGD_TGF$Sample,
               correlation = corfit_RGD$consensus.correlation)
#Apply empirical Bayes variance shrinkage for small n to model coefficents (NOT for constrats)
fit_RGD <- eBayes(fit_RGD)
colnames(design_RGD)

# Early Stage Analysis----

## Find DEP at D6----
contrast_D6_RGD <- makeContrasts(
  D6_TGF_vs_NoTGF = GroupD6_Early_TGF - GroupD6_Early_NoTGF,
  levels = design_RGD
)

#LogFC comes from model estimated NPX after limma bases correction for donor specific effects
fit_D6_RGD  <- contrasts.fit(fit_RGD, contrast_D6_RGD)
fit_D6_RGD  <- eBayes(fit_D6_RGD)
top_D6_RGD  <- topTable(fit_D6_RGD,
                        coef   = "D6_TGF_vs_NoTGF",
                        number = Inf)
sig_D6 <- top_D6_RGD %>%
  dplyr::filter(abs(logFC) >= 1,
                adj.P.Val <= 0.1)
write.csv(top_D6_RGD, file = "/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/Results/Proteins_Stats_D6.csv", row.names = TRUE)

## Find DEP at D11----
contrast_D11_RGD<- makeContrasts(
  D11_TGF_vs_NoTGF = GroupD11_Early_TGF - GroupD11_Early_NoTGF,
  levels = design_RGD
)

#LogFC comes from model estimated NPX after limma bases correction for donor specific effects
fit_D11_RGD  <- contrasts.fit(fit_RGD, contrast_D11_RGD)
fit_D11_RGD  <- eBayes(fit_D11_RGD)
top_D11_RGD  <- topTable(fit_D11_RGD,
                        coef   = "D11_TGF_vs_NoTGF",
                        number = Inf)
sig_D11 <- top_D11_RGD %>%
  dplyr::filter(abs(logFC) >= 1,
                adj.P.Val <= 0.1)

write.csv(top_D11_RGD, file = "/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/Results/Proteins_Stats_D11.csv", row.names = TRUE)

## Visualize Early Stage DEPs----

prot_interest <- rownames(sig_D6)
# Use raw NPX for visualization

meta_early <- meta_RGD_TGF %>%
  filter(Time %in% c("D6", "D11"),
         TGF_cond %in% c("Early_TGF", "Early_NoTGF")) %>%
  droplevels()

# proteins × samples matrix
expr_early <- expr_RGD_TGF[prot_interest, meta_early$SampleID]
pca_early <- prcomp(t(expr_early), scale. = TRUE)

library(ggplot2)

pca_df <- data.frame(
  PC1   = pca_early$x[, 1],
  PC2   = pca_early$x[, 2],
  Time  = meta_early$Time,
  TGF   = meta_early$TGF_cond,
  Group4 = interaction(meta_early$Time, meta_early$TGF_cond, sep = "_")
)


# percent variance explained
pc_var   <- pca_early$sdev^2
percent  <- round(100 * pc_var / sum(pc_var), 1)
pc1_lab  <- paste0("PC1 (", percent[1], "%)")
pc2_lab  <- paste0("PC2 (", percent[2], "%)")

pca_df$Group4 <- factor(
  pca_df$Group4,
  levels = c("D6_Early_NoTGF", "D6_Early_TGF",
             "D11_Early_NoTGF", "D11_Early_TGF")
)


get_hull <- function(df) {
  df[chull(df$PC1, df$PC2), ]
}

hulls <- pca_df %>%
  group_by(Group4) %>%
  do(get_hull(.))

# Make sure ordering is consistent
pca_df$Group4 <- factor(
  pca_df$Group4,
  levels = c("D6_Early_NoTGF", "D6_Early_TGF",
             "D11_Early_NoTGF", "D11_Early_TGF")
)

# Define color palette: blues = NoTGF, greens = TGF
cols_group <- c(
  "D6_Early_NoTGF"  = "#1f77b4",  # medium blue
  "D11_Early_NoTGF" = "#6baed6",  # lighter blue
  "D6_Early_TGF"    = "#238b45",  # medium green
  "D11_Early_TGF"   = "#74c476"   # lighter green
)

# Define shapes for each group
shapes_group <- c(
  "D6_Early_NoTGF"  = 16,  # solid circle
  "D6_Early_TGF"    = 17,  # solid triangle
  "D11_Early_NoTGF" = 15,  # solid square
  "D11_Early_TGF"   = 18   # solid diamond
)

ggplot(pca_df, aes(PC1, PC2,
                   color = Group4,
                   shape = Group4)) +
  # convex hulls with matching fill
  geom_polygon(data = hulls,
               aes(fill = Group4),
               alpha = 0.40,
               color = NA) +
  
  # solid points
  geom_point(size = 5, alpha = 0.95) +
  
  # manual colors & shapes
  scale_color_manual(values = cols_group) +
  scale_fill_manual(values = cols_group) +
  scale_shape_manual(values = shapes_group) +
  
  labs(
    x = pc1_lab,
    y = pc2_lab,
    color = "Group",
    shape = "Group",
    fill  = "Group"
  ) +
  
  theme_classic(base_size = 13) +
  theme(
    legend.position   = "right",
    legend.title      = element_text(size = 14, face = "bold"),
    legend.text       = element_text(size = 14),
    axis.title        = element_text(size = 16),
    axis.text         = element_text(size = 16),
    axis.line         = element_line(linewidth = 0.5, colour = "black"),
    axis.ticks        = element_line(linewidth = 0.5, colour = "black"),
    plot.title        = element_blank()
  )

#Heatmap



# 1) Add Group4 to meta_early and order samples by Group4
meta_early <- meta_early %>%
  mutate(Group4 = interaction(Time, TGF_cond, sep = "_")) %>%
  mutate(Group4 = factor(
    Group4,
    levels = c("D6_Early_NoTGF", "D6_Early_TGF",
               "D11_Early_NoTGF", "D11_Early_TGF")
  )) %>%
  arrange(Group4)

meta_early <- meta_early %>%
  mutate(
    Sample = factor(Sample, levels = c( "NHLF7","L115", "L116"))
  ) %>%
  arrange(Group4, Sample)


# 2) Reorder expression matrix columns to match this order
expr_heat <- expr_early[, meta_early$SampleID]

# 3) Column annotations: just Group4 (you can add Time/TGF later if you want)
# Add a sample annotation column


ann_col <- data.frame(
  Group4 = meta_early$Group4
)
rownames(ann_col) <- meta_early$SampleID

ann_colors <- list(
  Group4 = cols_group
)
# 4) Heatmap (row-scaled, no column clustering)


pheatmap(
  expr_heat,
  scale = "row",
  clustering_distance_rows = "correlation",
  clustering_method = "complete",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  show_colnames = TRUE,
  annotation_legend = TRUE,
  labels_col = meta_early$Sample,   # <-- display sample names visually
  color = colorRampPalette(c("blue", "white", "red"))(100),
  fontsize_col = 12
)

# Late Stage Analysis----

## ++TGF vs --TGF-----
### D16-----
contrast_D16_RGD_TGFcont_vs_NoTGF <- makeContrasts(
  D16_TGFcont_vs_NoTGF = GroupD16_TGF_D1_21 - GroupD16_NoTGF,
  levels = design_RGD
)

#LogFC comes from model estimated NPX after limma bases correction for donor specific effects
fit_D16_RGD_TGFcont_vs_NoTGF  <- contrasts.fit(fit_RGD, contrast_D16_RGD_TGFcont_vs_NoTGF)
fit_D16_RGD_TGFcont_vs_NoTGF  <- eBayes(fit_D16_RGD_TGFcont_vs_NoTGF)
top_D16_RGD_TGFcont_vs_NoTGF  <- topTable(fit_D16_RGD_TGFcont_vs_NoTGF,
                        coef   = "D16_TGFcont_vs_NoTGF",
                        number = Inf)
sig_D16_TGFcont_vs_NoTGF <- top_D16_RGD_TGFcont_vs_NoTGF %>%
  dplyr::filter(abs(logFC) >= 1,
                adj.P.Val <= 0.1)
write.csv(top_D16_RGD_TGFcont_vs_NoTGF, file = "/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/Results/Proteins_Stats_D16_TGFcont_vs_NoTGF.csv", row.names = TRUE)

### D21-----
contrast_D21_RGD_TGFcont_vs_NoTGF <- makeContrasts(
  D21_TGFcont_vs_NoTGF = GroupD21_TGF_D1_21 - GroupD21_NoTGF,
  levels = design_RGD
)

#LogFC comes from model estimated NPX after limma bases correction for donor specific effects
fit_D21_RGD_TGFcont_vs_NoTGF  <- contrasts.fit(fit_RGD, contrast_D21_RGD_TGFcont_vs_NoTGF)
fit_D21_RGD_TGFcont_vs_NoTGF  <- eBayes(fit_D21_RGD_TGFcont_vs_NoTGF)
top_D21_RGD_TGFcont_vs_NoTGF  <- topTable(fit_D21_RGD_TGFcont_vs_NoTGF,
                        coef   = "D21_TGFcont_vs_NoTGF",
                        number = Inf)
sig_D21_TGFcont_vs_NoTGF <- top_D21_RGD_TGFcont_vs_NoTGF %>%
  dplyr::filter(abs(logFC) >= 1,
                adj.P.Val <= 0.1)
write.csv(top_D21_RGD_TGFcont_vs_NoTGF, file = "/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/Results/Proteins_Stats_D21_TGFcont_vs_NoTGF.csv", row.names = TRUE)


## +/-TGF vs --TGF-----
### D16-----
contrast_D16_RGD_TGFwithdraw_vs_NoTGF <- makeContrasts(
  D16_TGFwithdraw_vs_NoTGF = GroupD16_TGF_D1_11 - GroupD16_NoTGF,
  levels = design_RGD
)

#LogFC comes from model estimated NPX after limma bases correction for donor specific effects
fit_D16_RGD_TGFwithdraw_vs_NoTGF  <- contrasts.fit(fit_RGD, contrast_D16_RGD_TGFwithdraw_vs_NoTGF)
fit_D16_RGD_TGFwithdraw_vs_NoTGF  <- eBayes(fit_D16_RGD_TGFwithdraw_vs_NoTGF)
top_D16_RGD_TGFwithdraw_vs_NoTGF  <- topTable(fit_D16_RGD_TGFwithdraw_vs_NoTGF,
                        coef   = "D16_TGFwithdraw_vs_NoTGF",
                        number = Inf)
sig_D16_TGFwithdraw_vs_NoTGF <- top_D16_RGD_TGFwithdraw_vs_NoTGF %>%
  dplyr::filter(abs(logFC) >= 1,
                adj.P.Val <= 0.1)
write.csv(top_D16_RGD_TGFwithdraw_vs_NoTGF, file = "/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/Results/Proteins_Stats_D16_TGFwithdraw_vs_NoTGF.csv", row.names = TRUE)

### D21-----
contrast_D21_RGD_TGFwithdraw_vs_NoTGF <- makeContrasts(
  D21_TGFwithdraw_vs_NoTGF = GroupD21_TGF_D1_11 - GroupD21_NoTGF,
  levels = design_RGD
)

#LogFC comes from model estimated NPX after limma bases correction for donor specific effects
fit_D21_RGD_TGFwithdraw_vs_NoTGF  <- contrasts.fit(fit_RGD, contrast_D21_RGD_TGFwithdraw_vs_NoTGF)
fit_D21_RGD_TGFwithdraw_vs_NoTGF  <- eBayes(fit_D21_RGD_TGFwithdraw_vs_NoTGF)
top_D21_RGD_TGFwithdraw_vs_NoTGF  <- topTable(fit_D21_RGD_TGFwithdraw_vs_NoTGF,
                        coef   = "D21_TGFwithdraw_vs_NoTGF",
                        number = Inf)
sig_D21_TGFwithdraw_vs_NoTGF <- top_D21_RGD_TGFwithdraw_vs_NoTGF %>%
  dplyr::filter(abs(logFC) >= 1,
                adj.P.Val <= 0.1)
write.csv(top_D21_RGD_TGFwithdraw_vs_NoTGF, file = "/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/Results/Proteins_Stats_D21_TGFwithdraw_vs_NoTGF.csv", row.names = TRUE)

## ++TGF vs +/-TGF-----
### D16-----
contrast_D16_RGD_TGFcontvs_withdrawTGF <- makeContrasts(
  D16_TGFcontvs_withdrawTGF = GroupD16_TGF_D1_21 - GroupD16_TGF_D1_11,
  levels = design_RGD
)

#LogFC comes from model estimated NPX after limma bases correction for donor specific effects
fit_D16_RGD_TGFcontvs_withdrawTGF  <- contrasts.fit(fit_RGD, contrast_D16_RGD_TGFcontvs_withdrawTGF)
fit_D16_RGD_TGFcontvs_withdrawTGF  <- eBayes(fit_D16_RGD_TGFcontvs_withdrawTGF)
top_D16_RGD_TGFcontvs_withdrawTGF  <- topTable(fit_D16_RGD_TGFcontvs_withdrawTGF,
                        coef   = "D16_TGFcontvs_withdrawTGF",
                        number = Inf)
sig_D16_TGFcontvs_withdrawTGF <- top_D16_RGD_TGFcontvs_withdrawTGF %>%
  dplyr::filter(abs(logFC) >= 1,
                adj.P.Val <= 0.1)
write.csv(top_D16_RGD_TGFcontvs_withdrawTGF, file = "/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/Results/Proteins_Stats_D16_TGFcont_vs_withdrawTGF.csv", row.names = TRUE)


## Visualize Late Stage DEPs----

prot_interest <- rownames(sig_D16)
# Use raw NPX for visualization

meta_early <- meta_RGD_TGF %>%
  filter(Time %in% c("D16", "D21"),
         TGF_cond %in% c("Early_TGF", "Early_NoTGF")) %>%
  droplevels()

# proteins × samples matrix
expr_early <- expr_RGD_TGF[prot_interest, meta_early$SampleID]
pca_early <- prcomp(t(expr_early), scale. = TRUE)

library(ggplot2)

pca_df <- data.frame(
  PC1   = pca_early$x[, 1],
  PC2   = pca_early$x[, 2],
  Time  = meta_early$Time,
  TGF   = meta_early$TGF_cond,
  Group4 = interaction(meta_early$Time, meta_early$TGF_cond, sep = "_")
)


# percent variance explained
pc_var   <- pca_early$sdev^2
percent  <- round(100 * pc_var / sum(pc_var), 1)
pc1_lab  <- paste0("PC1 (", percent[1], "%)")
pc2_lab  <- paste0("PC2 (", percent[2], "%)")

pca_df$Group4 <- factor(
  pca_df$Group4,
  levels = c("D16_Early_NoTGF", "D16_Early_TGF",
             "D21_Early_NoTGF", "D21_Early_TGF")
)


get_hull <- function(df) {
  df[chull(df$PC1, df$PC2), ]
}

hulls <- pca_df %>%
  group_by(Group4) %>%
  do(get_hull(.))

# Make sure ordering is consistent
pca_df$Group4 <- factor(
  pca_df$Group4,
  levels = c("D16_Early_NoTGF", "D16_Early_TGF",
             "D21_Early_NoTGF", "D21_Early_TGF")
)

# Define color palette: blues = NoTGF, greens = TGF
cols_group <- c(
  "D16_Early_NoTGF"  = "#1f77b4",  # medium blue
  "D21_Early_NoTGF" = "#6baeD16",  # lighter blue
  "D16_Early_TGF"    = "#238b45",  # medium green
  "D21_Early_TGF"   = "#74c476"   # lighter green
)

# Define shapes for each group
shapes_group <- c(
  "D16_Early_NoTGF"  = 16,  # solid circle
  "D16_Early_TGF"    = 17,  # solid triangle
  "D21_Early_NoTGF" = 15,  # solid square
  "D21_Early_TGF"   = 18   # solid diamond
)

ggplot(pca_df, aes(PC1, PC2,
                   color = Group4,
                   shape = Group4)) +
  # convex hulls with matching fill
  geom_polygon(data = hulls,
               aes(fill = Group4),
               alpha = 0.40,
               color = NA) +
  
  # solid points
  geom_point(size = 5, alpha = 0.95) +
  
  # manual colors & shapes
  scale_color_manual(values = cols_group) +
  scale_fill_manual(values = cols_group) +
  scale_shape_manual(values = shapes_group) +
  
  labs(
    x = pc1_lab,
    y = pc2_lab,
    color = "Group",
    shape = "Group",
    fill  = "Group"
  ) +
  
  theme_classic(base_size = 13) +
  theme(
    legend.position   = "right",
    legend.title      = element_text(size = 14, face = "bold"),
    legend.text       = element_text(size = 14),
    axis.title        = element_text(size = 16),
    axis.text         = element_text(size = 16),
    axis.line         = element_line(linewidth = 0.5, colour = "black"),
    axis.ticks        = element_line(linewidth = 0.5, colour = "black"),
    plot.title        = element_blank()
  )

#Heatmap



# 1) Add Group4 to meta_early and order samples by Group4
meta_early <- meta_early %>%
  mutate(Group4 = interaction(Time, TGF_cond, sep = "_")) %>%
  mutate(Group4 = factor(
    Group4,
    levels = c("D16_Early_NoTGF", "D16_Early_TGF",
               "D21_Early_NoTGF", "D21_Early_TGF")
  )) %>%
  arrange(Group4)

meta_early <- meta_early %>%
  mutate(
    Sample = factor(Sample, levels = c( "NHLF7","L115", "L116"))
  ) %>%
  arrange(Group4, Sample)


# 2) Reorder expression matrix columns to match this order
expr_heat <- expr_early[, meta_early$SampleID]

# 3) Column annotations: just Group4 (you can add Time/TGF later if you want)
# Add a sample annotation column


ann_col <- data.frame(
  Group4 = meta_early$Group4
)
rownames(ann_col) <- meta_early$SampleID

ann_colors <- list(
  Group4 = cols_group
)
# 4) Heatmap (row-scaled, no column clustering)


pheatmap(
  expr_heat,
  scale = "row",
  clustering_distance_rows = "correlation",
  clustering_method = "complete",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  show_colnames = TRUE,
  annotation_legend = TRUE,
  labels_col = meta_early$Sample,   # <-- display sample names visually
  color = colorRampPalette(c("blue", "white", "red"))(100),
  fontsize_col = 12
)


