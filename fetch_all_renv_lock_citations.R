lockfile <- renv::lockfile_read("renv.lock")
pkgs <- names(lockfile$Packages)

all_citations <- lapply(pkgs, citation)

# Write text file to output folder
output_citations_file <- here::here("output", "renv_lockfile_citations.txt")
sink(output_citations_file)
for (cit in all_citations) {
  print(cit)
}
sink()