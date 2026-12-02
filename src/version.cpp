#include "cpp11/R.hpp"

// Keep this version in sync with DESCRIPTION. It identifies the compiled library.
const char* RcppBigIntAlgos_version = "1.1.0";

[[cpp11::register]]
SEXP linked_version() {
    return Rf_mkString(RcppBigIntAlgos_version);
}
