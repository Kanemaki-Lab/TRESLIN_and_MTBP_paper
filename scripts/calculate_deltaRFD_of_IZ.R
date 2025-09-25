##### Created on 2024-09-10, v1.0
##### Modified on 2024-09-17, v1.1
##### R function to compute delta-RFD for each IZ

## 1. Input IZs in .bed format, output of OKseqHMM
## 2. Input RFD profile in .bw format, output of OKseqHMM
## 3. DelatRFD = (RFD_right - RFD_left)/2
## 4. RFD_left is the mean RFD of 5 bins centered at the left-most bin
## 5. RFD_right is the mean RFD of 5 bins centered at the right-most bin

## v1.1 Add a sample.name paramter

suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(rtracklayer))

calculate_delta_RFD <- function(iz.bed, rfd.bw, sample.name, out.folder, out.prefix) {
  # Load the input files
  iz_df <- read.table(iz.bed, sep = "\t")
  iz_df <- iz_df[, 1:3]
  colnames(iz_df) <- c("chr", "start", "end")
  
  rfd <- import(rfd.bw)
  rfd_df <- as(rfd, "data.frame")
  colnames(rfd_df) <- c("chr", "start", "end", "width", "strand", "rfd")
  
  # Check the number of IZs
  sample_name <- sample.name
  number_of_IZ <- nrow(iz_df)
  print(paste("Sample", sample_name, "has", number_of_IZ, "IZs"))
  
  # Ensure that the input data frames have the required columns
  stopifnot(all(c("chr", "start", "end") %in% colnames(iz_df)))
  stopifnot(all(c("chr", "start", "end", "rfd") %in% colnames(rfd_df)))
  
  # Function to calculate mean RFD for 5 bins centered at a given bin
  calculate_mean_rfd <- function(chr, bin_start, rfd_df) {
    center_index <- which(rfd_df$chr == chr & rfd_df$start == bin_start)
    if (length(center_index) == 0) {
      return(NA)  # Bin not found
    }
    start_index <- max(1, center_index - 2)
    end_index <- min(nrow(rfd_df), center_index + 2)
    subset <- rfd_df[start_index:end_index, ]
    return(mean(subset$rfd, na.rm = TRUE))
  }
  
  # Calculate delta-RFD for each IZ
  results <- lapply(1:nrow(iz_df), function(i) {
    iz <- iz_df[i, ]
    
    # Find the left-most and right-most bins
    left_bin_start <- iz$start
    right_bin_start <- iz$end - 999  # The start of the last 1kb bin in the IZ
    
    # Calculate mean RFD for left extremity
    left_rfd <- calculate_mean_rfd(iz$chr, left_bin_start, rfd_df)
    
    # Calculate mean RFD for right extremity
    right_rfd <- calculate_mean_rfd(iz$chr, right_bin_start, rfd_df)
    
    # Calculate delta-RFD
    delta_rfd <- (right_rfd - left_rfd)/2
    
    return(data.frame(
      chr = iz$chr,
      start = iz$start,
      end = iz$end,
      left_rfd = left_rfd,
      right_rfd = right_rfd,
      delta_rfd = delta_rfd
    ))
  })
  
  # Combine results into a single data frame
  result_df <- do.call(rbind, results)
  
  # Export the resultes
  write.table(result_df, paste0(out.folder, "/", out.prefix, "_", sample_name, "_deltaRFD_", number_of_IZ, "_IZs.csv"),
              sep = "\t", row.names = F, quote = F, col.names = T)
}
