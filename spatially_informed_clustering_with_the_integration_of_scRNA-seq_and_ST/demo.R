source("function.R")

# Loop through D values from 1 to 3
for (D in 1:3) {

  # Load corresponding data based on D value
  if (D == 1) {
    load(file = "./Data/07-10_MatrixCombined.Rdata")
  } else if (D == 2) {
    load(file = "./Data/69-72_MatrixCombined.Rdata")
  } else if (D == 3) {
    load(file = "./Data/73-76_MatrixCombined.Rdata")
  }

  lambda <- 1e4
  results <- data.frame()
  for (i in unique(MatrixCombined$Slice)) {
    slice_data <- MatrixCombined[MatrixCombined$Slice == i, ]
    processed <- TopoLa(slice_data[, CommonCellTypes], lambda)
    fit <- kmeansFunc_Iter(processed, 5, centers_old)
    iris <- as.numeric(fit$kmeans) - 1
    lab <- read.table(paste0("./Data/", i, "_labs.txt"))[, 1]
    metrics <- evalcluster(lab, iris)
    results <- rbind(results, data.frame(Dataset = i, lambda = lambda,
                                        NMI = metrics["NMI"], ARI = metrics["ARI"]))
  }
  # Print results
  print(results)

  # Append results to Result.csv
  result_file <- "./Result.csv"

  # Check if file exists to determine whether to write header
  if (file.exists(result_file)) {
    write.table(results, file = result_file, row.names = FALSE, col.names = FALSE, append = TRUE, sep = ",")
  } else {
    write.csv(results, file = result_file, row.names = FALSE)
  }
}
