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
library(org.Hs.eg.db)
library(clusterProfiler)
library(forcats)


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


### D21-----
contrast_D21_RGD_TGFcontvs_withdrawTGF <- makeContrasts(
  D21_TGFcontvs_withdrawTGF = GroupD21_TGF_D1_21 - GroupD21_TGF_D1_11,
  levels = design_RGD
)

#LogFC comes from model estimated NPX after limma bases correction for donor specific effects
fit_D21_RGD_TGFcontvs_withdrawTGF  <- contrasts.fit(fit_RGD, contrast_D21_RGD_TGFcontvs_withdrawTGF)
fit_D21_RGD_TGFcontvs_withdrawTGF  <- eBayes(fit_D21_RGD_TGFcontvs_withdrawTGF)
top_D21_RGD_TGFcontvs_withdrawTGF  <- topTable(fit_D21_RGD_TGFcontvs_withdrawTGF,
                        coef   = "D21_TGFcontvs_withdrawTGF",
                        number = Inf)
sig_D21_TGFcontvs_withdrawTGF <- top_D21_RGD_TGFcontvs_withdrawTGF %>%
  dplyr::filter(abs(logFC) >= 1,
                adj.P.Val <= 0.1)
write.csv(top_D21_RGD_TGFcontvs_withdrawTGF, file = "/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/Results/Proteins_Stats_D21_TGFcont_vs_withdrawTGF.csv", row.names = TRUE)

## Visualize Late Stage DEPs----

# Example: use the DEPs from D16 TGFcont vs NoTGF
prot_late <- rownames(sig_D6)

meta_late <- meta_RGD_TGF %>%
  filter(Time %in% c("D16", "D21"),
         TGF_cond %in% c("NoTGF", "TGF_D1_21", "TGF_D1_11")) %>%
  droplevels()

expr_late <- expr_RGD_TGF[prot_late, meta_late$SampleID]
pca_late  <- prcomp(t(expr_late), scale. = TRUE)

pca_late_df <- data.frame(
  PC1    = pca_late$x[, 1],
  PC2    = pca_late$x[, 2],
  Time   = meta_late$Time,
  TGF    = meta_late$TGF_cond,
  Sample = meta_late$Sample,
  Group6 = interaction(meta_late$Time, meta_late$TGF_cond, sep = "_")
)

# % variance explained
pc_var_late  <- pca_late$sdev^2
percent_late <- round(100 * pc_var_late / sum(pc_var_late), 1)
pc1_lab_late <- paste0("PC1 (", percent_late[1], "%)")
pc2_lab_late <- paste0("PC2 (", percent_late[2], "%)")

# Set factor order for 6 late groups
pca_late_df$Group6 <- factor(
  pca_late_df$Group6,
  levels = c("D16_NoTGF", "D16_TGF_D1_21", "D16_TGF_D1_11",
             "D21_NoTGF", "D21_TGF_D1_21", "D21_TGF_D1_11")
)


hulls_late <- pca_late_df %>%
  dplyr::group_by(Group6) %>%
  dplyr::do(get_hull(.))

# Color palette: blues = NoTGF, greens = continuous TGF, oranges = withdrawal
cols_group_late <- c(
  "D16_NoTGF"      = "#1f77b4",
  "D21_NoTGF"      = "#6baed6",
  "D16_TGF_D1_21"  = "#238b45",
  "D21_TGF_D1_21"  = "#74c476",
  "D16_TGF_D1_11"  = "#e6550d",
  "D21_TGF_D1_11"  = "#fd8d3c"
)

# Shapes for each group (you can tweak)
shapes_group_late <- c(
  "D16_NoTGF"      = 16,  # circle
  "D16_TGF_D1_21"  = 17,  # triangle
  "D16_TGF_D1_11"  = 15,  # square
  "D21_NoTGF"      = 1,   # open circle
  "D21_TGF_D1_21"  = 2,   # open triangle
  "D21_TGF_D1_11"  = 0    # open square
)

ggplot(pca_late_df, aes(PC1, PC2,
                        color = Group6,
                        shape = Group6)) +
  geom_polygon(data = hulls_late,
               aes(fill = Group6),
               alpha = 0.40,
               color = NA) +
  geom_point(size = 5, alpha = 0.95) +
  scale_color_manual(values = cols_group_late) +
  scale_fill_manual(values  = cols_group_late) +
  scale_shape_manual(values = shapes_group_late) +
  labs(
    x = pc1_lab_late,
    y = pc2_lab_late,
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


# Add Group6 and set explicit ordering
meta_late <- meta_late %>%
  mutate(Group6 = interaction(Time, TGF_cond, sep = "_")) %>%
  mutate(Group6 = factor(
    Group6,
    levels = c("D16_NoTGF", "D16_TGF_D1_21", "D16_TGF_D1_11",
               "D21_NoTGF", "D21_TGF_D1_21", "D21_TGF_D1_11")
  )) %>%
  # sample ordering within each group: L115, L116, NHLF7
  mutate(Sample = factor(Sample, levels = c("L115", "L116", "NHLF7"))) %>%
  arrange(Group6, Sample)

# reorder expression matrix columns accordingly
expr_late_heat <- expr_late[, meta_late$SampleID]

# column annotation
ann_col_late <- data.frame(
  Group6 = meta_late$Group6
)
rownames(ann_col_late) <- meta_late$SampleID

ann_colors_late <- list(
  Group6 = cols_group_late
)

pheatmap(
  expr_late_heat,
  scale = "row",
  clustering_distance_rows = "correlation",
  clustering_method = "complete",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col    = ann_col_late,
  annotation_colors = ann_colors_late,
  show_colnames     = TRUE,
  annotation_legend = TRUE,
  labels_col        = meta_late$Sample,      # show L115/L116/NHLF7
  color             = colorRampPalette(c("blue", "white", "red"))(100),
  fontsize_col      = 12
)

## Visualize all timepoints  ----

# 1) Which proteins to visualize?
prot_all <- rownames(sig_D6)


meta_all <- meta_RGD %>%
  filter(Time %in% c("D1", "D6", "D11", "D16", "D21")) %>%
  droplevels()

expr_all <- expr_RGD[prot_all, meta_all$SampleID]

pca_all <- prcomp(t(expr_all), scale. = TRUE)

pca_all_df <- data.frame(
  PC1      = pca_all$x[, 1],
  PC2      = pca_all$x[, 2],
  Time     = meta_all$Time,
  TGF_cond = meta_all$TGF_cond,
  Sample   = meta_all$Sample,
  GroupAll = interaction(meta_all$Time, meta_all$TGF_cond, sep = "_")
)

# % variance explained
pc_var_all  <- pca_all$sdev^2
percent_all <- round(100 * pc_var_all / sum(pc_var_all), 1)
pc1_lab_all <- paste0("PC1 (", percent_all[1], "%)")
pc2_lab_all <- paste0("PC2 (", percent_all[2], "%)")

# Explicit ordering of time x condition groups
pca_all_df$GroupAll <- factor(
  pca_all_df$GroupAll,
  levels = c(
    "D1_Baseline",
    "D6_Early_NoTGF",  "D6_Early_TGF",
    "D11_Early_NoTGF", "D11_Early_TGF",
    "D16_NoTGF",       "D16_TGF_D1_21",  "D16_TGF_D1_11",
    "D21_NoTGF",       "D21_TGF_D1_21",  "D21_TGF_D1_11"
  )
)

# Helper for convex hull
get_hull <- function(df) df[chull(df$PC1, df$PC2), ]

hulls_all <- pca_all_df %>%
  dplyr::group_by(GroupAll) %>%
  dplyr::do(get_hull(.))


cols_group_all <- c(
  "D1_Baseline"        = "#08306B",  # darkest navy
  "D6_Early_NoTGF"     = "#08519C",
  "D11_Early_NoTGF"    = "#2171B5",
  "D16_NoTGF"          = "#4292C6",
  "D21_NoTGF"          = "#6BAED6",


  "D6_Early_TGF"       = "#00441B",  # dark forest
  "D11_Early_TGF"      = "#006D2C",  # medium forest
  "D16_TGF_D1_21"      = "#238B45",  # vivid green
  "D21_TGF_D1_21"      = "#41AB5D",  # lighter green

  "D16_TGF_D1_11"      = "#CC4C02",  # vivid orange
  "D21_TGF_D1_11"      = "#FE9929"   # lighter orange
)


# Shapes by condition type (keeps legend smaller)
shapes_cond_all <- c(
  "Baseline"    = 16,  # circle
  "Early_NoTGF" = 16,  # circle
  "Early_TGF"   = 17,  # triangle
  "NoTGF"       = 16,  # circle (late NoTGF)
  "TGF_D1_21"   = 17,  # triangle
  "TGF_D1_11"   = 15   # filled square
)



ggplot(pca_all_df,
       aes(PC1, PC2,
           color = GroupAll,
           shape = TGF_cond)) +
  geom_polygon(data = hulls_all,
               aes(fill = GroupAll),
               alpha = 0.40,
               color = NA) +
  geom_point(size = 5, alpha = 0.95) +
  scale_color_manual(values = cols_group_all) +
  scale_fill_manual(values  = cols_group_all) +
  scale_shape_manual(values = shapes_cond_all) +
  labs(
    x = pc1_lab_all,
    y = pc2_lab_all,
    color = "Time × TGF condition",
    shape = "TGF condition",
    fill  = "Time × TGF condition"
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

library(pheatmap)

meta_all <- meta_all %>%
  mutate(GroupAll = interaction(Time, TGF_cond, sep = "_")) %>%
  mutate(GroupAll = factor(
    GroupAll,
    levels = c(
      "D1_Baseline",
      "D6_Early_NoTGF",  "D6_Early_TGF",
      "D11_Early_NoTGF", "D11_Early_TGF",
      "D16_NoTGF",       "D16_TGF_D1_21",  "D16_TGF_D1_11",
      "D21_NoTGF",       "D21_TGF_D1_21",  "D21_TGF_D1_11"
    )
  )) %>%
  # Sample order within each group
  mutate(Sample = factor(Sample, levels = c("L115", "L116", "NHLF7"))) %>%
  arrange(GroupAll, Sample)

expr_all_heat <- expr_all[, meta_all$SampleID]

ann_col_all <- data.frame(
  GroupAll = meta_all$GroupAll
)
rownames(ann_col_all) <- meta_all$SampleID

ann_colors_all <- list(
  GroupAll = cols_group_all
)

pheatmap(
  expr_all_heat,
  scale = "row",
  clustering_distance_rows = "correlation",
  clustering_method        = "complete",
  cluster_rows             = TRUE,
  cluster_cols             = FALSE,
  annotation_col           = ann_col_all,
  annotation_colors        = ann_colors_all,
  show_colnames            = TRUE,
  annotation_legend        = TRUE,
  labels_col               = meta_all$Sample,  # L115/L116/NHLF7
  color                    = colorRampPalette(c("blue", "white", "red"))(100),
  fontsize_col             = 12
)

# Pathway Analysis----


# Map the proteins to genes
assay2gene <- c(
  "CSF-1"          = "CSF1",
  "MCP-4"          = "CCL13",
  "MCP-2"          = "CCL8",
  "TGF-alpha"      = "TGFA",
  "HGF"            = "HGF",
  "OPG"            = "TNFRSF11B",
  "IL8"            = "CXCL8",
  "FGF-19"         = "FGF19",
  "CXCL1"          = "CXCL1",
  "CDCP1"          = "CDCP1",
  "MMP-10"         = "MMP10",
  "MMP-1"          = "MMP1",
  "MCP-1"          = "CCL2",
  "CCL11"          = "CCL11",
  "MCP-3"          = "CCL7",
  "CCL20"          = "CCL20",
  "IL6"            = "IL6",
  "SLAMF1"         = "SLAMF1",
  "TNFSF14"        = "TNFSF14",
  "CXCL6"          = "CXCL6",
  "VEGFA"          = "VEGFA",
  "TNFB"           = "LTA",       # TNF-beta = lymphotoxin alpha (LTA)
  "LIF"            = "LIF",
  "IL-20"          = "IL20",
  "CXCL5"          = "CXCL5",
  "IL-18R1"        = "IL18R1",
  "IL-10RB"        = "IL10RB",
  "CCL28"          = "CCL28",
  "ADA"            = "ADA",
  "STAMBP"         = "STAMBP",
  "GDNF"           = "GDNF",
  "FGF-21"         = "FGF21",
  "NRTN"           = "NRTN",
  "IL-15RA"        = "IL15RA",
  "ST1A1"          = "SULT1A1",
  "IL-12B"         = "IL12B",
  "CASP-8"         = "CASP8",
  "TRANCE"         = "TNFSF11",   # RANKL
  "CD6"            = "CD6",
  "CD244"          = "CD244",
  "Flt3L"          = "FLT3LG",
  "NT-3"           = "NTF3",
  "IL13"           = "IL13",
  "uPA"            = "PLAU",
  "SCF"            = "KITLG",
  "SIRT2"          = "SIRT2",
  "CST5"           = "CST5",
  "CD5"            = "CD5",
  "CD8A"           = "CD8A",
  "TSLP"           = "TSLP",
  "IL-24"          = "IL24",
  "IL7"            = "IL7",
  "IL-17A"         = "IL17A",
  "CXCL10"         = "CXCL10",
  "CCL23"          = "CCL23",
  "IFN-gamma"      = "IFNG",
  "IL5"            = "IL5",
  "IL4"            = "IL4",
  "IL-20RA"        = "IL20RA",
  "LAP TGF-beta-1" = "TGFB1",
  "IL-1 alpha"     = "IL1A",
  "PD-L1"          = "CD274",
  "CCL25"          = "CCL25",
  "OSM"            = "OSM",
  "ARTN"           = "ARTN",
  "IL10"           = "IL10",
  "AXIN1"          = "AXIN1",
  "IL2"            = "IL2",
  "4E-BP1"         = "EIF4EBP1",
  "FGF-23"         = "FGF23",
  "DNER"           = "DNER",
  "FGF-5"          = "FGF5",
  "IL-10RA"        = "IL10RA",
  "IL33"           = "IL33",
  "CXCL11"         = "CXCL11",
  "IL-17C"         = "IL17C",
  "TWEAK"          = "TNFSF12",
  "EN-RAGE"        = "S100A12",
  "IL-22 RA1"      = "IL22RA1",
  "TNFRSF9"        = "TNFRSF9",
  "CXCL9"          = "CXCL9",
  "TNF"            = "TNF",
  "LIF-R"          = "LIFR",
  "CCL3"           = "CCL3",
  "Beta-NGF"       = "NGF",
  "CD40"           = "CD40",
  "CX3CL1"         = "CX3CL1",
  "CCL19"          = "CCL19",
  "TRAIL"          = "TNFSF10",
  "IL-2RB"         = "IL2RB",
  "CCL4"           = "CCL4",
  "IL18"           = "IL18"
)

# All 92 genes
all_assays<-rownames(top_D6_RGD)
background_genes <- unique(na.omit(assay2gene[all_assays]))

# D6 significant protein assays
d6_assays <- rownames(sig_D6)
# map to gene symbols
d6_genes <- unique(na.omit(assay2gene[d6_assays]))

# Over-representation analysis at D6 (TGF vs NoTGF)
ego_D6 <- enrichGO(
  gene          = d6_genes,
  universe      = background_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",          # Biological Process
  pAdjustMethod = "BH",
  pvalueCutoff  = 1,           # you can tighten if needed
  qvalueCutoff  = 1,
  readable      = TRUE
)
ego_D6_res <- as.data.frame(ego_D6)
write.csv(ego_D6_res, file = "/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/Results/GOPathway_D6_TGFvsNoTGF.csv", row.names = TRUE)

# D11 significant protein assays
d11_assays <- rownames(sig_D11)
# map to gene symbols
d11_genes <- unique(na.omit(assay2gene[d11_assays]))

# Over-representation analysis at D11 (TGF vs NoTGF)
ego_D11 <- enrichGO(
  gene          = d11_genes,
  universe      = background_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",          # Biological Process
  pAdjustMethod = "BH",
  pvalueCutoff  = 1,           # you can tighten if needed
  qvalueCutoff  = 1,
  readable      = TRUE
)
ego_D11_res <- as.data.frame(ego_D11)
write.csv(ego_D11_res, file = "/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/Results/GOPathway_D11_TGFvsNoTGF.csv", row.names = TRUE)


# D16 significant protein assays-TGFcont vs NOTGF
d16_TGFcont_vs_NoTGF_assays <- rownames(sig_D16_TGFcont_vs_NoTGF)
# map to gene symbols
d16_TGFcont_vs_NoTGF_genes <- unique(na.omit(assay2gene[d16_TGFcont_vs_NoTGF_assays]))

# Over-representation analysis at D16 (Cont TGF vs No TGF)
ego_D16_TGFcont_vs_NoTGF <- enrichGO(
  gene          = d16_TGFcont_vs_NoTGF_genes,
  universe      = background_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",          # Biological Process
  pAdjustMethod = "BH",
  pvalueCutoff  = 1,           # you can tighten if needed
  qvalueCutoff  = 1,
  readable      = TRUE
)
ego_D16_TGFcont_vs_NoTGF_res <- as.data.frame(ego_D16_TGFcont_vs_NoTGF)
write.csv(ego_D16_TGFcont_vs_NoTGF_res, file = "/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/Results/GOPathway_D16_TGFcontvsNoTGF.csv", row.names = TRUE)



# D16 significant protein assays-TGF withdraw vs No TGF
d16_TGFwithdraw_vs_NoTGF_assays <- rownames(sig_D16_TGFwithdraw_vs_NoTGF)
# map to gene symbols
d16_TGFwithdraw_vs_NoTGF_genes <- unique(na.omit(assay2gene[d16_TGFwithdraw_vs_NoTGF_assays]))

# Over-representation analysis at D16 (TGF withdraw vs No TGF)
ego_D16_TGFwithdraw_vs_NoTGF <- enrichGO(
  gene          = d16_TGFwithdraw_vs_NoTGF_genes,
  universe      = background_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",          # Biological Process
  pAdjustMethod = "BH",
  pvalueCutoff  = 1,           # you can tighten if needed
  qvalueCutoff  = 1,
  readable      = TRUE
)
ego_D16_TGFwithdraw_vs_NoTGF_res <- as.data.frame(ego_D16_TGFwithdraw_vs_NoTGF)
write.csv(ego_D16_TGFwithdraw_vs_NoTGF_res, file = "/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/Results/GOPathway_D16_TGFwithvsNoTGF.csv", row.names = TRUE)


# D21 significant protein assays-TGFcont vs NOTGF
D21_TGFcont_vs_NoTGF_assays <- rownames(sig_D21_TGFcont_vs_NoTGF)
# map to gene symbols
D21_TGFcont_vs_NoTGF_genes <- unique(na.omit(assay2gene[D21_TGFcont_vs_NoTGF_assays]))

# Over-representation analysis at D21 (Cont TGF vs No TGF)
ego_D21_TGFcont_vs_NoTGF <- enrichGO(
  gene          = D21_TGFcont_vs_NoTGF_genes,
  universe      = background_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",          # Biological Process
  pAdjustMethod = "BH",
  pvalueCutoff  = 1,           # you can tighten if needed
  qvalueCutoff  = 1,
  readable      = TRUE
)
ego_D21_TGFcont_vs_NoTGF_res <- as.data.frame(ego_D21_TGFcont_vs_NoTGF)
write.csv(ego_D21_TGFcont_vs_NoTGF_res, file = "/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/Results/GOPathway_D21_TGFcontvsNoTGF.csv", row.names = TRUE)

# D21 significant protein assays-TGF withdraw vs No TGF
D21_TGFwithdraw_vs_NoTGF_assays <- rownames(sig_D21_TGFwithdraw_vs_NoTGF)
# map to gene symbols
D21_TGFwithdraw_vs_NoTGF_genes <- unique(na.omit(assay2gene[D21_TGFwithdraw_vs_NoTGF_assays]))

# Over-representation analysis at D21 (TGF withdraw vs No TGF)
ego_D21_TGFwithdraw_vs_NoTGF <- enrichGO(
  gene          = D21_TGFwithdraw_vs_NoTGF_genes,
  universe      = background_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",          # Biological Process
  pAdjustMethod = "BH",
  pvalueCutoff  = 1,           # you can tighten if needed
  qvalueCutoff  = 1,
  readable      = TRUE
)
ego_D21_TGFwithdraw_vs_NoTGF_res <- as.data.frame(ego_D21_TGFwithdraw_vs_NoTGF)
write.csv(ego_D21_TGFwithdraw_vs_NoTGF_res, file = "/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/Results/GOPathway_D21_TGFwithvsNoTGF.csv", row.names = TRUE)




# Convert "3/92" -> numeric 3/92
ratio_to_numeric <- function(x) {
  sapply(x, function(s) {
    parts <- str_split(s, "/", simplify = TRUE)
    as.numeric(parts[1]) / as.numeric(parts[2])
  })
}

# Build per-condition plot-ready dataframe from an enrichResult
prep_enrich_df <- function(enrich_obj, condition_name) {
  if (is.null(enrich_obj)) return(NULL)
  res <- as.data.frame(enrich_obj)
  if (nrow(res) == 0) return(NULL)

  res %>%
    mutate(
      Condition = condition_name,
      GeneRatioNum = ratio_to_numeric(GeneRatio),
      # Keep a compact label (optional)
      TermLabel = Description
    )
}



df_list <- list(
  D6  = prep_enrich_df(ego_D6,  "D6_TGF_vs_NoTGF"),
  D11 = prep_enrich_df(ego_D11, "D11_TGF_vs_NoTGF"),
  D16_cont = prep_enrich_df(ego_D16_TGFcont_vs_NoTGF,     "D16_TGFcont_vs_NoTGF"),
  D16_wd   = prep_enrich_df(ego_D16_TGFwithdraw_vs_NoTGF, "D16_TGFwithdraw_vs_NoTGF"),
  D21_cont = prep_enrich_df(ego_D21_TGFcont_vs_NoTGF,     "D21_TGFcont_vs_NoTGF"),
  D21_wd   = prep_enrich_df(ego_D21_TGFwithdraw_vs_NoTGF, "D21_TGFwithdraw_vs_NoTGF")
)

df_all <- bind_rows(df_list) %>%
  filter(!is.na(pvalue))

terms_union <- df_all %>%
  filter(pvalue <= 0.05) %>%
  distinct(ID) %>%
  pull(ID)

terms_D6 <- ego_D6_res %>%
  filter(pvalue <= 0.05) %>%
  distinct(ID) %>%
  pull(ID)

pathway_D6 <- ego_D6_res %>%
  filter(pvalue <= 0.05) %>%
  distinct(Description) %>%
  pull(Description)

length(terms_union)


# Update plot function to use fixed levels
plot_enrich_dot_p_fixed <- function(df, terms_keep, term_order, title = NULL) {
  df2 <- df %>%
    filter(ID %in% terms_keep) %>%
    mutate(
      TermLabel = factor(Description, levels = rev(term_order))  # rev => smallest p at top
    )

  if (nrow(df2) == 0) {
    return(ggplot() + theme_void() + ggtitle(paste0(title %||% "", "\n(no terms from union present)")))
  }

  ggplot(df2, aes(x = GeneRatioNum, y = TermLabel)) +
    geom_point(aes(size = Count, color = pvalue)) +
    scale_color_gradient(
      low  = "red",
      high = "white",
      limits = c(0.001, 0.1),
      oob = scales::squish,
      name = "p-value"
    ) +
    scale_size_continuous(
  limits = c(1, 4),
  range  = c(1, 8),     # point size on the plot (tune visually
  breaks = 1:4,
  name   = "Count"
  )+
    coord_cartesian(xlim = c(0, 1)) +
    labs(title = title, x = "GeneRatio", y = NULL, color = "p-value", size = "Count") +
    theme_classic(base_size = 13)+
    theme(
      axis.title.x = element_text(size = 18, face = "bold"),
      axis.text.x  = element_text(size = 16,,angle = 45,hjust = 1),
      axis.text.y  = element_text(size = 16),
      plot.title   = element_text(size = 18, face = "bold")
    )
}



term_order <- c(
  # Core migration/motility programs
  "cell migration",
  "cell motility",
  "locomotion",
  "taxis",
  "chemotaxis",
  "cell chemotaxis",
  "granulocyte migration",
  "granulocyte chemotaxis",
  "eosinophil migration",
  "eosinophil chemotaxis",
  "regulation of cell migration",
  "positive regulation of cell migration",
  "regulation of cell motility",
  "positive regulation of cell motility",
  "regulation of locomotion",
  "positive regulation of locomotion",
  # Chemokine-driven signaling
  "chemokine-mediated signaling pathway",
  "response to chemokine",
  "cellular response to chemokine",
  "cellular response to chemical stimulus",
  # Morphogenesis/structure
  "cell morphogenesis",
  "anatomical structure morphogenesis",
  "regulation of anatomical structure morphogenesis",
  "animal organ morphogenesis",
  "morphogenesis of an epithelium",
  # Antimicrobial/killing
  "antimicrobial humoral response",
  "antimicrobial humoral immune response mediated by antimicrobial peptide",
  "killing of cells of another organism",
  "disruption of cell in another organism",
  "disruption of anatomical structure in another organism",
  # Signaling/homeostasis
  "cell-cell signaling",
  "intracellular calcium ion homeostasis"
)


p_D6 <- plot_enrich_dot_p_fixed(
  df_all %>% filter(Condition == "D6_TGF_vs_NoTGF"),
  terms_union,
  term_order,
  title = "D6:+TNF vs -TNF"
)

p_D11 <- plot_enrich_dot_p_fixed(
  df_all %>% filter(Condition == "D11_TGF_vs_NoTGF"),
  terms_union,
  term_order,
  title = "D11:+TNF vs -TNF"
)

p_D16_cont <- plot_enrich_dot_p_fixed(
  df_all %>% filter(Condition == "D16_TGFcont_vs_NoTGF"),
  terms_union,
  term_order,
  title = "D16:++TGF vs --TGF"
)

p_D16_wd <- plot_enrich_dot_p_fixed(
  df_all %>% filter(Condition == "D16_TGFwithdraw_vs_NoTGF"),
  terms_union,
  term_order,
  title = "D16:+/-TGF vs --TGF"
)

p_D21_cont <- plot_enrich_dot_p_fixed(
  df_all %>% filter(Condition == "D21_TGFcont_vs_NoTGF"),
  terms_union,
  term_order,
  title = "D21:++TGF vs --TGF"
)

p_D21_wd <- plot_enrich_dot_p_fixed(
  df_all %>% filter(Condition == "D21_TGFwithdraw_vs_NoTGF"),
  terms_union,
  term_order,
  title = "D21:+/-TGF vs --TGF"
)

p_D6_sigonly <- plot_enrich_dot_p_fixed(
  df_all %>% filter(Condition == "D6_TGF_vs_NoTGF"),
  terms_D6,
  pathway_D6,
  title = "D6:+TNF vs -TNF"
)


# Print
p_D6_sigonly

p_D6
p_D11
p_D16_cont
p_D16_wd
p_D21_cont
p_D21_wd

# Boxplot for individual proteins----


prot <- "MCP-4"

# keep same set of timepoints as your PCA/heatmap
meta_hgf <- meta_RGD %>%
  filter(Time %in% c("D1", "D6", "D11", "D16", "D21")) %>%
  mutate(
    GroupAll = interaction(Time, TGF_cond, sep = "_"),
    GroupAll = factor(GroupAll, levels = c(
      "D1_Baseline",
      "D6_Early_NoTGF",  "D6_Early_TGF",
      "D11_Early_NoTGF", "D11_Early_TGF",
      "D16_NoTGF",       "D16_TGF_D1_21",  "D16_TGF_D1_11",
      "D21_NoTGF",       "D21_TGF_D1_21",  "D21_TGF_D1_11"
    )),
    Sample = factor(Sample, levels = c("L115", "L116", "NHLF7"))
  ) %>%
  arrange(GroupAll, Sample)

# pull NPX for HGF from expression matrix
hgf_df <- meta_hgf %>%
  mutate(
    NPX = as.numeric(expr_RGD[prot, SampleID])
  ) %>%
  filter(!is.na(NPX))

p_hgf <- ggplot(hgf_df, aes(x = GroupAll, y = NPX, fill = GroupAll)) +
  geom_boxplot(
    width = 0.72,
    outlier.shape = NA,
    alpha = 0.65,
    linewidth = 0.5
  ) +
  geom_jitter(
    aes(shape = TGF_cond),
    width = 0.14,
    size = 3.0,
    alpha = 0.95
  ) +
  scale_fill_manual(values = cols_group_all, guide = "none") +
  scale_shape_manual(values = shapes_cond_all) +
  labs(
    title = paste0(prot,":NPX across conditions"),
    x = NULL,
    y = "NPX",
    shape = "TGF condition"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title      = element_text(face = "bold", size = 16),
    axis.text.x     = element_text(angle = 45, hjust = 1, vjust = 1, size = 16),
    axis.text.y     = element_text(size = 16),
    axis.title.y    = element_text(size = 16),
    legend.title    = element_text(face = "bold", size = 18),
    legend.text     = element_text(size = 14)
  )

p_hgf

