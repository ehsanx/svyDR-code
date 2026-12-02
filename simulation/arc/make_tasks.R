plan <- data.frame(scenario = c("A", "B", "A", "B", "C", "C", "E4", "E4", "stress-A", "stress-A", "stress-B"),
                   blocks   = c(60L, 60L, 30L, 30L, 60L, 30L, 60L, 30L, 60L, 30L, 60L),
                   npop     = c(1000L, 1000L, 500L, 500L, 250L, 250L, 250L, 250L, 250L, 250L, 250L),
                   stringsAsFactors = FALSE)
per <- as.integer(Sys.getenv("SVY_POPS_PER_TASK", "16"))
stopifnot(per >= 1L)
first <- 1001L
lines <- do.call(rbind, lapply(seq_len(nrow(plan)), function(i) {
  a <- seq(first, first + plan$npop[i] - 1L, by = per)
  data.frame(scenario = plan$scenario[i], blocks = plan$blocks[i], k_from = a, k_to = pmin(a + per - 1L, first + plan$npop[i] - 1L))
}))

heavy <- lines$scenario == "B" & lines$blocks == 60L & lines$k_from <= 1250L
lines <- rbind(lines[heavy, ], lines[!heavy, ])
outf <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(outf)) stop("usage: Rscript simulation/arc/make_tasks.R <tasks file>")
con <- file(outf, "wb")
writeLines(c(paste(names(lines), collapse = "\t"), do.call(paste, c(unname(as.list(lines)), sep = "\t"))), con, sep = "\n")
close(con)
message(sprintf("%d tasks, %d replicates (%d populations x 4); %d populations per task",
                nrow(lines), 4L * sum(lines$k_to - lines$k_from + 1L), sum(lines$k_to - lines$k_from + 1L), per))
