// Reduced Groebner basis in lexicographic order of polynomials over Q, by
// FLINT's Buchberger algorithm after the denominators of each polynomial are
// cleared.
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mpoly.h>

extern "C" {

/* The npolys polynomials p_i = sum_t num[t]/den[t] * x^exps[t*nvars:(t+1)*nvars],
 * with terms[i] terms each, in lexicographic order x_1 > ... > x_nvars.
 * buffer receives "m\n" with the number m of basis elements, then per element
 * "terms\n" and one line "coefficient e1 ... en" per term, with primitive
 * integer coefficients. The basis is bounded by max_basis elements and
 * max_terms terms per element.
 * Returns 0 on success, 1 when buffer is too small, 2 when a number does not
 * fit in 64 bits, 3 on invalid input and 4 when a limit is exceeded. */
int fsym_mpoly_groebner(int nvars, int npolys, const int64_t *terms,
                        const int64_t *exps, const int64_t *num, const int64_t *den,
                        int64_t max_basis, int64_t max_terms, char *buffer, size_t size)
{
    if (nvars < 1 || npolys < 1) return 3;
    int status = 0;
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_ctx_init(ctx, nvars, ORD_LEX);
    fmpz_mpoly_vec_t input, basis, reduced;
    fmpz_mpoly_vec_init(input, 0, ctx);
    fmpz_mpoly_vec_init(basis, 0, ctx);
    fmpz_mpoly_vec_init(reduced, 0, ctx);
    fmpz_mpoly_t poly;
    fmpz_mpoly_init(poly, ctx);
    fmpz_t lcm, scale, coefficient;
    fmpz_init(lcm);
    fmpz_init(scale);
    fmpz_init(coefficient);
    ulong *exponents = static_cast<ulong *>(flint_malloc(nvars * sizeof(ulong)));
    slong offset = 0;
    for (int i = 0; i < npolys && status == 0; ++i) {
        fmpz_one(lcm);
        for (slong t = offset; t < offset + terms[i]; ++t) {
            if (den[t] <= 0) status = 3;
            fmpz_set_si(scale, den[t]);
            fmpz_lcm(lcm, lcm, scale);
        }
        fmpz_mpoly_zero(poly, ctx);
        for (slong t = offset; t < offset + terms[i] && status == 0; ++t) {
            fmpz_divexact_si(scale, lcm, den[t]);
            fmpz_mul_si(coefficient, scale, num[t]);
            for (int v = 0; v < nvars; ++v) {
                if (exps[t * nvars + v] < 0) status = 3;
                exponents[v] = static_cast<ulong>(exps[t * nvars + v]);
            }
            fmpz_mpoly_push_term_fmpz_ui(poly, coefficient, exponents, ctx);
        }
        fmpz_mpoly_sort_terms(poly, ctx);
        fmpz_mpoly_combine_like_terms(poly, ctx);
        if (!fmpz_mpoly_is_zero(poly, ctx)) fmpz_mpoly_vec_append(input, poly, ctx);
        offset += terms[i];
    }
    std::string text;
    if (status == 0 && input->length == 0) status = 3;
    if (status == 0) {
        // Coefficients beyond 4096 bits would not come back through 64-bit
        // integers anyway.
        if (!fmpz_mpoly_buchberger_naive_with_limits(basis, input, max_basis, max_terms,
                                                      4096, ctx)) {
            status = 4;
        } else {
            fmpz_mpoly_vec_autoreduction_groebner(reduced, basis, ctx);
        }
    }
    if (status == 0) {
        char line[64];
        std::snprintf(line, sizeof line, "%ld\n", static_cast<long>(reduced->length));
        text += line;
        for (slong k = 0; k < reduced->length && status == 0; ++k) {
            const fmpz_mpoly_struct *element = fmpz_mpoly_vec_entry(reduced, k);
            slong length = fmpz_mpoly_length(element, ctx);
            std::snprintf(line, sizeof line, "%ld\n", static_cast<long>(length));
            text += line;
            for (slong term = 0; term < length; ++term) {
                fmpz_mpoly_get_term_coeff_fmpz(coefficient, element, term, ctx);
                if (!fmpz_fits_si(coefficient)) {
                    status = 2;
                    break;
                }
                fmpz_mpoly_get_term_exp_ui(exponents, element, term, ctx);
                text += std::to_string(fmpz_get_si(coefficient));
                for (int v = 0; v < nvars; ++v) {
                    text += ' ';
                    text += std::to_string(exponents[v]);
                }
                text += '\n';
            }
        }
    }
    if (status == 0) {
        if (text.size() + 1 > size) {
            status = 1;
        } else {
            std::memcpy(buffer, text.c_str(), text.size() + 1);
        }
    }
    flint_free(exponents);
    fmpz_clear(coefficient);
    fmpz_clear(scale);
    fmpz_clear(lcm);
    fmpz_mpoly_clear(poly, ctx);
    fmpz_mpoly_vec_clear(reduced, ctx);
    fmpz_mpoly_vec_clear(basis, ctx);
    fmpz_mpoly_vec_clear(input, ctx);
    fmpz_mpoly_ctx_clear(ctx);
    return status;
}

}  // extern "C"
