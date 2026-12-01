# Direct application dependencies identified by source inspection.
# These are NOT a frozen dependency lockfile.
packages <- c("shiny", "ggplot2")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) install.packages(missing, repos="https://cloud.r-project.org")
print(vapply(packages, function(p) as.character(packageVersion(p)), character(1)))
print(sessionInfo())
