# =====================================================
# Project 4: Protein-Protein Interaction (PPI) Analysis
# =====================================================

# Load libraries
library(STRINGdb)
library(igraph)
library(tidyverse)

# Set working directory (change if needed)
setwd("C:/Users/bhargavi/Downloads/projects/PPI_Network_Analysis_4")

# Read DEG file
deg <- read.csv("data/DEGs.csv")

# Check data
head(deg)
colnames(deg)

# Create STRING database object
string_db <- STRINGdb$new(
  version = "11.5",
  species = 9606,
  score_threshold = 400
)

# Map Ensembl IDs to STRING IDs
mapped <- string_db$map(
  deg,
  "X",
  removeUnmappedRows = TRUE
)

# View mapping results
head(mapped)

# Get protein-protein interactions
ppi <- string_db$get_interactions(
  mapped$STRING_id
)

# Check interactions
nrow(ppi)
head(ppi)

# Save interaction table
write.csv(
  ppi,
  "results/PPI_interactions.csv",
  row.names = FALSE
)

# Create network graph
g <- graph_from_data_frame(
  ppi,
  directed = FALSE
)

# Network statistics
cat("Number of Nodes:", vcount(g), "\n")
cat("Number of Edges:", ecount(g), "\n")

# Use first 1000 interactions for visualization
ppi_small <- ppi[1:1000, ]

g_small <- graph_from_data_frame(
  ppi_small,
  directed = FALSE
)

# Save network plot
png(
  "plots/PPI_network.png",
  width = 1200,
  height = 1200
)

plot(
  g_small,
  vertex.size = 5,
  vertex.label = NA,
  edge.arrow.size = 0.2,
  main = "Protein-Protein Interaction Network"
)

dev.off()

# Check output files
list.files("results")
list.files("plots")

cat("PPI Network Analysis Completed Successfully!\n")