##### Created on 2024-07-12, v1
##### This function normalizes raw read counts in fwd.bdg and rev.bdg by total sequencing depth (fwd + rev)

## RPM (Reads Per Million) = number of reads per bin / total number of reads (in millions)

## It takes 5 parameters as input:
## fwd.bdg              path to fwd.bdg file
## rev.bdg              path to rev.bdg file
## out.file.prefix      prefix of output files
## sample.name          sample name
## chr.size             path to .chrom.sizes file

## Outpute four files: 1. fwd_cov_RPM_sort.bedgraph and its corresponding .bw file 2. rev_cov_RPM_sort.bedgraph and its corresponding .bw file

## bedGraphToBigWig from UCSC is required
## No smoothing is performed

suppressPackageStartupMessages(library(dplyr))

norm.by.depth <- function(fwd.bdg, rev.bdg, out.file.prefix, sample.name, chr.size) {
    
    print(paste("Sequencing depth normalization for", sample.name))
  
    fwd_data <- read.table(fwd.bdg,
                           sep = "\t",
                           col.names = c("chr", "start", "end", "score"))
    
    rev_data <- read.table(rev.bdg,
                           sep = "\t",
                           col.names = c("chr", "start", "end", "score"))
  
    fwd_data$score <- as.numeric(fwd_data$score)
    rev_data$score <- as.numeric(rev_data$score)
    
    # Compute the sequencing depth
    fwd_depth <- sum(fwd_data$score)
    rev_depth <- sum(rev_data$score)
    total_depth <- fwd_depth + rev_depth
    norm.factor <- total_depth / 1000000

    cat("Forward total number of reads:", fwd_depth, "\n")
    cat("Reverse total number of reads:", rev_depth, "\n")
    cat("Total sequencing depth:", total_depth, "\n")
    
    # Normalize fwd read counts with total sequencing depth
    fwd_data.norm <- mutate(fwd_data, norm.score = score / norm.factor)
    fwd_data.norm <- fwd_data.norm[, c("chr", "start", "end", "norm.score")]
    colnames(fwd_data.norm)[4] <- "score"

    fwd_out.bdg <- paste(out.file.prefix, "_fwd_cov_RPM.bedgraph", sep = "")
    write.table(fwd_data.norm,
                file = fwd_out.bdg,
                sep = "\t",
                row.names = F,
                col.names = F,
                quote = F)
    
    fwd_out.sort.bdg <- paste(out.file.prefix, "_fwd_cov_RPM_sort.bedgraph", sep = "")
    fwd_out.bw <- paste(out.file.prefix, "_fwd_cov_RPM.bw", sep = "")
    
    system(paste("sort -k1,1 -k2,2n", fwd_out.bdg, ">", fwd_out.sort.bdg))
    system(paste("~/tools/UCSC/bedGraphToBigWig",
                 fwd_out.sort.bdg,
                 chr.size,
                 fwd_out.bw))
    system(paste("rm", fwd_out.bdg))

    # Normalize rev read counts with total sequencing depth
    rev_data.norm <- mutate(rev_data, norm.score = score / norm.factor)
    rev_data.norm <- rev_data.norm[, c("chr", "start", "end", "norm.score")]
    colnames(rev_data.norm)[4] <- "score"

    rev_out.bdg <- paste(out.file.prefix, "_rev_cov_RPM.bedgraph", sep = "")
    write.table(rev_data.norm,
                file = rev_out.bdg,
                sep = "\t",
                row.names = F,
                col.names = F,
                quote = F)
    
    rev_out.sort.bdg <- paste(out.file.prefix, "_rev_cov_RPM_sort.bedgraph", sep = "")
    rev_out.bw <- paste(out.file.prefix, "_rev_cov_RPM.bw", sep = "")
    
    system(paste("sort -k1,1 -k2,2n", rev_out.bdg, ">", rev_out.sort.bdg))
    system(paste("~/tools/UCSC/bedGraphToBigWig",
                 rev_out.sort.bdg,
                 chr.size,
                 rev_out.bw))
    system(paste("rm", rev_out.bdg))
}
