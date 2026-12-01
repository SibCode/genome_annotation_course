# Load the circlize package
library(circlize)
library(tidyverse)
library(ComplexHeatmap)

# Define paths
workdir <- "/data/users/sbertschinger/genome_annotation_course"
fasta_dir <- file.path(workdir, "output", "EDTA_FLYE")

# Load the TE annotation GFF3 file
gff_file <- file.path(fasta_dir, "assembly.fasta.mod.EDTA.TEanno.gff3") 
gff_data <- read.table(gff_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)

# Check the superfamilies present in the GFF3 file, and their counts
print(table(gff_data$V3))

# custom ideogram data
## Read the index file that has the lengths of the scaffolds (.fai file)
fai_file <- file.path(fasta_dir, "assembly.fasta.mod.fai")

if (!file.exists(fai_file)) {
    stop(paste("FAI file not found at", fai_file, 
               "\nPlease run samtools faidx first or ensure the bash script generates it"))
}

custom_ideogram <- read.table(fai_file, header = FALSE, stringsAsFactors = FALSE)
custom_ideogram$chr <- custom_ideogram$V1
custom_ideogram$start <- 1
custom_ideogram$end <- custom_ideogram$V2
custom_ideogram <- custom_ideogram[, c("chr", "start", "end")]
custom_ideogram <- custom_ideogram[order(custom_ideogram$end, decreasing = TRUE), ]
cat("Total length of top 20 scaffolds:", sum(custom_ideogram$end[1:20]), "\n")

# Select only the first 20 longest scaffolds
custom_ideogram <- custom_ideogram[1:20, ]

# Function to filter GFF3 data based on Superfamily (You need one track per Superfamily)
filter_superfamily <- function(gff_data, superfamily, custom_ideogram) {
    filtered_data <- gff_data[gff_data$V3 == superfamily, ] %>%
        as.data.frame() %>%
        mutate(chrom = V1, start = V4, end = V5, strand = V6) %>%
        select(chrom, start, end, strand) %>%
        filter(chrom %in% custom_ideogram$chr)
    return(filtered_data)
}

pdf("02-TE_density.pdf", width = 10, height = 10)
gaps <- c(rep(1, length(custom_ideogram$chr) - 1), 5) # Add a gap between scaffolds, more gap for the last scaffold
circos.par(start.degree = 90, gap.after = 1, track.margin = c(0, 0), gap.degree = gaps)
# Initialize the circos plot with the custom ideogram
circos.genomicInitialize(custom_ideogram)

# Plot TE density
circos.genomicDensity(filter_superfamily(gff_data, "Gypsy_LTR_retrotransposon", custom_ideogram), 
                      count_by = "number", col = "darkgreen", track.height = 0.07, window.size = 1e5)
circos.genomicDensity(filter_superfamily(gff_data, "Copia_LTR_retrotransposon", custom_ideogram), 
                      count_by = "number", col = "darkred", track.height = 0.07, window.size = 1e5)
circos.clear()

lgd <- Legend(
    title = "Superfamily", 
    at = c("Gypsy_LTR_retrotransposon", "Copia_LTR_retrotransposon"),
    legend_gp = gpar(fill = c("darkgreen", "darkred"))
)
draw(lgd, x = unit(8, "cm"), y = unit(10, "cm"), just = c("center"))

dev.off()

# Now plot all your most abundant TE superfamilies in one plot

# Plot the distribution of Athila and CRM clades (known centromeric TEs in Brassicaceae).
# You need to run the TEsorter on TElib to get the clades classification from the TE library