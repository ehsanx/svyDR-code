args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript application/download_nhanes.R [raw directory]")
destination <- if (length(args)) args[1] else "raw-nhanes"
dir.create(destination, recursive = TRUE, showWarnings = FALSE)

years <- c(I = 2015, J = 2017)
for (cycle in names(years)) {
  for (component in c("DEMO", "SLQ", "BMX", "SMQ", "PAQ", "DPQ")) {
    table <- paste(component, cycle, sep = "_")
    path <- file.path(destination, paste0(table, ".rds"))
    if (file.exists(path)) {
      data <- readRDS(path)
    } else {
      url <- sprintf("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%d/DataFiles/%s.xpt", years[[cycle]], table)
      xpt <- tempfile(fileext = ".xpt")
      data <- tryCatch({
        status <- utils::download.file(url, xpt, mode = "wb", quiet = TRUE)
        if (status != 0L) stop("Download failed for ", table)
        foreign::read.xport(xpt)
      }, finally = unlink(xpt))
    }
    if (!is.data.frame(data) || !nrow(data) || !"SEQN" %in% names(data) || anyNA(data$SEQN) || anyDuplicated(data$SEQN)) {
      stop("Invalid data for ", table)
    }
    if (!file.exists(path)) saveRDS(data, path)
    cat(table, nrow(data), "rows\n")
  }
}
