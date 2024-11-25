# Serenity Jones

# EPP 622 Final Project - DESeq2 tutorial
date: "2024-11-25"

Install all necessary packages. Here, I downloaded DESeq2, pasilla, tidyverse, pheatmap, RColorBrewer.

```{r}
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("DESeq2")

BiocManager::install("pasilla")

BiocManager::install("tidyverse")

BiocManager::install("pheatmap")

BiocManager::install("RColorBrewer")

```

I set my working directory to the folder where my HTSeq file could be found.

```{r}
getwd()
setwd("/Users/renny/OneDrive/Desktop/EPP622")

```

Load all needed libraries.

```{r}
library(DESeq2)
library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(readr)

```

specify a variable which points to the directory in which the htseq-count output files are located.

```{r}
directory <- "/Users/renny/OneDrive/Desktop/EPP622"

```

I manually imported the count data from the HTSeq file into the object counts.

```{r}
counts <- read.csv("/Users/renny/OneDrive/Desktop/EPP622/GSE233370_HTseqALL.csv", row.names = 1)

```

Create a metadata table that matches the samples with experimental conditions and put into the object coldata.

```{r}
coldata <- data.frame(
    sample = colnames(counts),
    condition = c("control","control","control", "race2","race2","race2","race3","race3","race3")
)
coldata$condition <- factor(coldata$condition)

```

Perform the DESeq2 analysis

```{r}
library(DESeq2)

# Create DESeq2 dataset and put into the object dds

dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = coldata,
    design = ~ condition
)
# Run DESeq2 pipeline on the object dds

dds <- DESeq(dds)

# Results for differential expression
results <- results(dds)

# View top results
head(results)

```

Visualize results with different plots.

```{r}
# MA Plot
plotMA(results, ylim = c(-2, 2))

# Volcano plot
  if (!requireNamespace('BiocManager', quietly = TRUE))
    install.packages('BiocManager')

  BiocManager::install('EnhancedVolcano')
  
library(EnhancedVolcano)
EnhancedVolcano(results,
  lab = rownames(results),
  x = 'log2FoldChange',
  y = 'pvalue'
)

# PCA Plot
vsd <- vst(dds)
plotPCA(vsd, intgroup = "condition")

```

Knit RMarkdown folder into an HTML.
