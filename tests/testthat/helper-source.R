# Load the pipeline functions for the tests
root <- normalizePath(file.path("..", ".."), winslash = "/")
for (f in list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE)) source(f)
