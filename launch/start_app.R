# Starts sc-annotate: installs any missing packages into the user's R library, then opens the
# app in the web browser. Run by the Start sc-annotate launchers from the top folder of the app.

pkgs <- c("shiny", "bslib", "ggplot2", "scattermore", "DT", "qs2", "Matrix", "scales", "shinyFiles")

# ---- Packages ----
lib <- path.expand(Sys.getenv("R_LIBS_USER"))
if (!dir.exists(lib)) dir.create(lib, recursive = TRUE)
.libPaths(c(lib, .libPaths()))

installed <- function(p) vapply(p, requireNamespace, logical(1), quietly = TRUE)
missing   <- pkgs[!installed(pkgs)]
if (length(missing) > 0) {
  message("First start: installing ", paste(missing, collapse = ", "), ". This takes a few minutes.")
  install.packages(missing, lib = lib, repos = "https://cloud.r-project.org")
}
missing <- pkgs[!installed(pkgs)]
if (length(missing) > 0) stop("These packages could not be installed: ", paste(missing, collapse = ", "))

# ---- Start ----
message("Starting sc-annotate in your web browser. Close this window to stop the app.")
shiny::runApp("app", launch.browser = TRUE)
