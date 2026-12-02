# Load all package source files directly for testing internal functions.
# This is needed because internal functions (prefixed with .) are not
# exported and can only be accessed via ::: in installed packages.
# Running tests via devtools::test() (load_all) makes them available.

# This helper is intentionally empty when running via devtools::test().
# devtools::load_all() loads all source files including internals.
