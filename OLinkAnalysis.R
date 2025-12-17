library(readxl)
# Import Dataset----
Onlink_data <- read_excel("/Users/jyotirmoyroy/Desktop/Baker Lab Collab/Baker-Lab-OLink-Analysis/organized olink.xlsx")

# Develop Metadata Based on SampleID----
library(dplyr)
library(stringr)

library(dplyr)
library(stringr)

olink_meta <- Onlink_data %>%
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


unique(olink_meta$Time)
olink_meta %>%
  filter(is.na(Time))

