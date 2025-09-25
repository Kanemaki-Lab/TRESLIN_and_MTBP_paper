##### Modified on 2023-08-17, version 1.2
##### The function calculates genome-wide delta-RFD profiles.

## It takes 5 parameters as input:
## input.bdg      path to the input file (RFD.bdg)
## out.prefix     prefix of output file  
## sample.name    sample name
## sliding.win    the size of sliding window (in kb), must be an even number
## chr.size       path to .chrom.sizes file

suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyr))
suppressPackageStartupMessages(library(zoo))

delta.score <- function(input.bdg, out.prefix, sample.name, sliding.win, chr.size) {
  
  input <- read.table(input.bdg,
                      sep = "\t",
                      col.names = c("chr", "start", "end", "score"))
  
  print(paste("Calculate Delta score for", sample.name))
  
  w = sliding.win
  
  tracks.delta <- input %>%
    arrange(chr, start) %>%
    group_by(chr) %>%
    mutate(delta = lead(score, n = w/2, order_by = start) - lag(score, n = w/2, order_by = start)) %>%
    ungroup() %>%
    mutate(delta = replace_na(delta, 0)) %>%
    dplyr::select(chr, start, end, delta)

  out.name <- paste0(out.prefix, "_deltaRFD_sw", sliding.win, "kb")
  
  write.table(tracks.delta,
              file = paste0(out.name, ".bedgraph"),
              sep = "\t",
              quote = FALSE,
              row.names = FALSE,
              col.names = FALSE)
  
  system(paste("sort -k1,1 -k2,2n", paste0(out.name, ".bedgraph"), ">", paste0(out.name, ".sort.bedgraph")))
  system(paste("~/tools/UCSC/bedGraphToBigWig",
               paste0(out.name, ".sort.bedgraph"),
               chr.size,
               paste0(out.name, ".bw")))
  system(paste("rm", paste0(out.name, ".bedgraph")))
  
  print(paste("Done for", sample.name))
}
