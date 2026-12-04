### Configuration
################################################################################
# Repository root. Override SCANALYSIS_PATH to use a different checkout path.
path_to_scanalysis = Sys.getenv("SCANALYSIS_PATH", unset = getwd())

# Path to list with parameter settings
# Needed for running sc-analysis from RStudio or command line
# Basic settings (default: basic_settings.R in path_to_scanalysis)
path_to_basic_settings = NULL
# Advanced settings (default: advanced_settings.R in path_to_scanalysis)
path_to_advanced_settings = NULL

