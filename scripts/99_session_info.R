# ==============================================================================
# 99_session_info.R
# Saves one consolidated record of R and package versions for the whole analysis.
# Packages are detected from the library()/require() calls found in scripts/*.R.
# ==============================================================================
project_dir <- here::here()  # project root (folder with the .Rproj / .here file)
scripts <- list.files(file.path(project_dir, "scripts"), pattern = "\\.R$", full.names = TRUE)
txt  <- unlist(lapply(scripts, readLines, warn = FALSE))
pkgs <- unique(sub("^.*(library|require)\\(([A-Za-z0-9.]+).*$", "\\2",
                   grep("(library|require)\\([A-Za-z0-9.]+", txt, value = TRUE)))
pkgs <- sort(pkgs[nzchar(pkgs)])
ver  <- vapply(pkgs, function(p) tryCatch(as.character(packageVersion(p)), error = function(e) "NOT INSTALLED"), "")
out  <- c(R.version.string, paste("Platform:", R.version$platform), paste("Seed: 42 (set in every script)"), "",
          "Packages called with library()/require() in scripts/*.R:", paste0("  ", pkgs, " ", ver), "",
          "Full session:", capture.output(sessionInfo()))
writeLines(out, file.path(project_dir, "results/tables/sessionInfo_all.txt"))
writeLines(paste(pkgs, ver), file.path(project_dir, "packages_used.txt"))
cat(out, sep = "\n")
