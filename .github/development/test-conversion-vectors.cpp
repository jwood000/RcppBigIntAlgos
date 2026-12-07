// Development-only wrappers for the actual conversion implementations.
[[cpp11::register]]
cpp11::writable::strings conversion_gmp(SEXP input, bool negatives) {
    const int size = TYPEOF(input) == RAWSXP ?
        CppConvert::GetBigzSize(input, "input") : Rf_length(input);
    std::vector<mpz_class> values(size);
    CppConvert::convertMPZVector(input, values, size, "input", negatives);
    // Allocate R output only after the converter has released its source view.
    cpp11::writable::strings result(size);
    for (int i = 0; i < size; ++i) result[i] = values[i].get_str();
    return result;
}

[[cpp11::register]]
SEXP conversion_standard(SEXP input, bool integerOutput, bool integerType,
                         bool whole, bool negatives, bool numericOnly) {
    const VecType type = integerType ? VecType::Integer : VecType::Numeric;
    if (integerOutput) {
        std::vector<int> values;
        CppConvert::convertVector(input, values, type, "input", numericOnly,
                                  whole, negatives);
        return cpp11::writable::integers(values);
    }
    std::vector<double> values;
    CppConvert::convertVector(input, values, type, "input", numericOnly,
                              whole, negatives);
    return cpp11::writable::doubles(values);
}
