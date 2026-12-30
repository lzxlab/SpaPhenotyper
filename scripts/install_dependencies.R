# Run in a project library if you prefer to isolate R dependencies.
required <- c("data.table", "deldir", "dplyr", "tidyr", "magrittr", "dbscan", "purrr", "rlang")
absent <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
if (length(absent)) install.packages(absent, repos="https://cloud.r-project.org")
print(sapply(required, function(pkg) as.character(packageVersion(pkg))))
