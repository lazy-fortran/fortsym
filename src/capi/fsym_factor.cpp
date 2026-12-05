// Complete factorisation over Q of a polynomial in several variables, by
// FLINT's fmpz_mpoly_factor after the denominators are cleared.
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>

#include <flint/flint.h>
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpz_mpoly_factor.h>

namespace {

bool fits(const fmpz_t value)
{
    return fmpz_fits_si(value) != 0;
}

}  // namespace

extern "C" {

/* Factors p = sum_t num[t]/den[t] * x^exps[t*nvars:(t+1)*nvars] over Q.
 * buffer receives "cn cd\nm\n" with the rational constant cn/cd and the
 * number m of factors, then per factor "multiplicity terms\n" and one line
 * "coefficient e1 ... en" per term with integer coefficients.
 * Returns 0 on success, 1 when buffer is too small, 2 when a number does not
 * fit in 64 bits, 3 on invalid input or a failed factorisation. */
int fsym_mpoly_factor(int nvars, int nterms, const int64_t *exps,
                      const int64_t *num, const int64_t *den, char *buffer,
                      size_t size)
{
    if (nvars < 1 || nterms < 1) return 3;
    for (int t = 0; t < nterms; ++t) {
        if (den[t] <= 0) return 3;
        for (int v = 0; v < nvars; ++v) {
            if (exps[t * nvars + v] < 0) return 3;
        }
    }
    int status = 0;
    fmpz_t lcm, coefficient, scale;
    fmpz_init_set_ui(lcm, 1);
    fmpz_init(coefficient);
    fmpz_init(scale);
    for (int t = 0; t < nterms; ++t) {
        fmpz_set_si(scale, den[t]);
        fmpz_lcm(lcm, lcm, scale);
    }
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_ctx_init(ctx, nvars, ORD_LEX);
    fmpz_mpoly_t poly;
    fmpz_mpoly_init(poly, ctx);
    ulong *exponents = static_cast<ulong *>(flint_malloc(nvars * sizeof(ulong)));
    for (int t = 0; t < nterms; ++t) {
        fmpz_divexact_si(scale, lcm, den[t]);
        fmpz_mul_si(coefficient, scale, num[t]);
        for (int v = 0; v < nvars; ++v) {
            exponents[v] = static_cast<ulong>(exps[t * nvars + v]);
        }
        fmpz_mpoly_push_term_fmpz_ui(poly, coefficient, exponents, ctx);
    }
    fmpz_mpoly_sort_terms(poly, ctx);
    fmpz_mpoly_combine_like_terms(poly, ctx);

    fmpz_mpoly_factor_t factors;
    fmpz_mpoly_factor_init(factors, ctx);
    std::string text;
    if (fmpz_mpoly_is_zero(poly, ctx) || !fmpz_mpoly_factor(factors, poly, ctx)) {
        status = 3;
    } else {
        fmpq_t constant;
        fmpq_init(constant);
        fmpq_set_fmpz_frac(constant, factors->constant, lcm);
        if (!fits(fmpq_numref(constant)) || !fits(fmpq_denref(constant))) status = 2;
        char line[64];
        std::snprintf(line, sizeof line, "%ld %ld\n%ld\n",
                      static_cast<long>(fmpz_get_si(fmpq_numref(constant))),
                      static_cast<long>(fmpz_get_si(fmpq_denref(constant))),
                      static_cast<long>(factors->num));
        text += line;
        fmpq_clear(constant);
        for (slong k = 0; k < factors->num && status == 0; ++k) {
            const fmpz_mpoly_struct *factor = factors->poly + k;
            if (!fits(factors->exp + k)) {
                status = 2;
                break;
            }
            slong length = fmpz_mpoly_length(factor, ctx);
            std::snprintf(line, sizeof line, "%ld %ld\n",
                          static_cast<long>(fmpz_get_si(factors->exp + k)),
                          static_cast<long>(length));
            text += line;
            for (slong term = 0; term < length; ++term) {
                fmpz_mpoly_get_term_coeff_fmpz(coefficient, factor, term, ctx);
                if (!fits(coefficient)) {
                    status = 2;
                    break;
                }
                fmpz_mpoly_get_term_exp_ui(exponents, factor, term, ctx);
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
    fmpz_mpoly_factor_clear(factors, ctx);
    flint_free(exponents);
    fmpz_mpoly_clear(poly, ctx);
    fmpz_mpoly_ctx_clear(ctx);
    fmpz_clear(scale);
    fmpz_clear(coefficient);
    fmpz_clear(lcm);
    return status;
}

}  // extern "C"
