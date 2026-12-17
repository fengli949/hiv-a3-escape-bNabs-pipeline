#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 00_install_lassie_patched.R
# LASSIE (phraber/lassie) was last updated in 2019 and uses `class(x) == "..."`
# comparisons that raise "the condition has length > 1" errors in R >= 4.2.
# This script downloads the source, patches those comparisons to inherits(),
# and installs the patched copy. Run once.
# ---------------------------------------------------------------------------
if (requireNamespace("lassie", quietly = TRUE) &&
    isTRUE(attr(utils::packageDescription("lassie"), "patched_for_R4"))) {
  message("Patched lassie already installed."); quit(save = "no")
}
need <- c("seqinr", "pixmap", "shiny")           # LASSIE imports; install if missing
for (p in need) if (!requireNamespace(p, quietly = TRUE))
  install.packages(p, repos = "https://cloud.r-project.org")

tmp <- tempfile(); dir.create(tmp)
tgz <- file.path(tmp, "lassie.tar.gz")
download.file("https://codeload.github.com/phraber/lassie/tar.gz/refs/heads/master",
              tgz, mode = "wb")
untar(tgz, exdir = tmp)
src <- file.path(tmp, "lassie-master")

for (f in list.files(file.path(src, "R"), pattern = "\\.R$", full.names = TRUE)) {
  x <- readLines(f, warn = FALSE); y <- x
  # special case first
  y <- gsub('is.vector\\(x\\) & class\\(x\\) == "character"',
            'is.vector(x) && is.character(x)', y)
  # class(obj) != "cls"  ->  !inherits(obj, "cls")
  y <- gsub('class\\(([^()]+)\\) *!= *("[A-Za-z]+")', '!inherits(\\1, \\2)', y)
  # class(obj) == "cls"  ->  inherits(obj, "cls")
  y <- gsub('class\\(([^()]+)\\) *== *("[A-Za-z]+")', 'inherits(\\1, \\2)', y)
  if (!identical(x, y)) writeLines(y, f)
}
# mark as patched
d <- readLines(file.path(src, "DESCRIPTION"))
writeLines(c(d, "Patched_for_R4: TRUE"), file.path(src, "DESCRIPTION"))
install.packages(src, repos = NULL, type = "source")
message("Done. Check with: library(lassie)")
