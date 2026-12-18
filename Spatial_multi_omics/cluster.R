args <- commandArgs(trailingOnly = TRUE)
input_csv <- args[[1]]
k_arg <- args[[2]]
output_csv <- args[[3]]
diag_csv <- args[[4]]
model_name <- args[[5]]
seed <- as.integer(args[[6]])
max_g <- as.integer(args[[7]])
set.seed(seed)
suppressMessages(library(mclust))
x <- as.matrix(read.csv(input_csv, header = FALSE, check.names = FALSE))
if (k_arg == "auto") {
  upper <- max(2L, min(max_g, nrow(x) - 1L))
  g_values <- seq(2L, upper)
} else {
  g_values <- as.integer(k_arg)
}
fit <- Mclust(x, G = g_values, modelNames = model_name, verbose = FALSE)
if (is.null(fit$classification)) {
  stop("Mclust returned NULL classification")
}
write.csv(data.frame(cluster = as.integer(fit$classification)), output_csv, row.names = FALSE)
diag <- data.frame(
  modelName = as.character(fit$modelName),
  G = as.integer(fit$G),
  bic = as.numeric(fit$bic),
  stringsAsFactors = FALSE
)
write.csv(diag, diag_csv, row.names = FALSE)
