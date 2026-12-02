# Adapted from rlang's standalone-linked-version.R (rlang authors, Unlicense),
# following the check used in RcppAlgos:
# https://github.com/r-lib/rlang/blob/main/R/standalone-linked-version.R

CheckLinkedVersion <- function(pkg) {
    ns <- asNamespace(pkg)
    # Use the namespace being loaded, even when other libraries contain the package.
    version <- as.character(getNamespaceVersion(ns))
    linkedVersionPtr <- ns[[paste0("_", pkg, "_linked_version")]]

    if (is.null(linkedVersionPtr)) {
        detail <- "The compiled library's version information is missing."
    } else {
        # Construct the call so R CMD check need not resolve a variable .Call target.
        linkedVersion <- do.call(".Call", list(linkedVersionPtr))
        if (identical(linkedVersion, version)) {
            return(invisible(NULL))
        }
        detail <- sprintf(
            "The DLL version (%s) does not match package version (%s).",
            linkedVersion, version
        )
    }

    stop(paste(
        sprintf("The %s package is not properly installed.", pkg),
        detail,
        sprintf("Reinstall %s in a fresh R session, then restart R.", pkg),
        sep = "\n"
    ), call. = FALSE)
}
