test_that("the compiled library matches the loaded package version", {
    ns <- asNamespace("RcppBigIntAlgos")
    expect_identical(ns$linked_version(),
                     as.character(getNamespaceVersion(ns)))
    expect_silent(ns$CheckLinkedVersion("RcppBigIntAlgos"))
})

test_that("a mismatched compiled library reports how to repair the installation", {
    check <- getFromNamespace("CheckLinkedVersion", "RcppBigIntAlgos")
    environment(check) <- list2env(list(
        getNamespaceVersion = function(ns) "0.0.0"
    ), parent = environment(check))

    expect_error(check("RcppBigIntAlgos"),
                 "does not match package version \\(0[.]0[.]0\\)")
    expect_error(check("RcppBigIntAlgos"),
                 "Reinstall RcppBigIntAlgos in a fresh R session, then restart R")
})

test_that("a library without version information reports a clear error", {
    check <- getFromNamespace("CheckLinkedVersion", "RcppBigIntAlgos")
    environment(check) <- list2env(list(
        asNamespace = function(pkg) new.env(parent = emptyenv()),
        getNamespaceVersion = function(ns) utils::packageVersion("RcppBigIntAlgos")
    ), parent = environment(check))

    expect_error(check("RcppBigIntAlgos"),
                 "compiled library's version information is missing")
    expect_error(check("RcppBigIntAlgos"),
                 "Reinstall RcppBigIntAlgos in a fresh R session, then restart R")
})
