// Optional accelerator for EA_supplement.R --replay --fast.
// The original simulation draws an (n+1)-by-d orientation matrix between
// references. The new scores do not use it. For L'Ecuyer-CMRG with Inversion,
// advance the two MRG32k3a recurrences by two uniforms per skipped normal.
#include <Rcpp.h>
#include <cstdint>
using namespace Rcpp;
using u64 = std::uint64_t;
struct Matrix3 { u64 a[3][3]; };

// Each factor is below 2^32. Reduce each product before adding the terms.
static Matrix3 multiply(const Matrix3& a, const Matrix3& b, u64 m) {
  Matrix3 c = {};
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      for (int k = 0; k < 3; k++)
        c.a[i][j] += (a.a[i][k] * b.a[k][j]) % m;
      c.a[i][j] %= m;
    }
  }
  return c;
}

static Matrix3 power(Matrix3 a, u64 n, u64 m) {
  Matrix3 result = {{{1,0,0},{0,1,0},{0,0,1}}};
  while (n) {
    if (n & 1) result = multiply(result, a, m);
    n >>= 1;
    if (n) a = multiply(a, a, m);
  }
  return result;
}

static void advance_state(const Matrix3& jump, int *x, u64 m) {
  int y[3];
  for (int i = 0; i < 3; i++) {
    u64 s = 0;
    for (int k = 0; k < 3; k++)
      s += (jump.a[i][k] * std::uint32_t(x[k])) % m;
    y[i] = static_cast<int>(std::uint32_t(s % m));
  }
  for (int i = 0; i < 3; i++) x[i] = y[i];
}

// [[Rcpp::export(rng=false)]]
NumericMatrix ea_bank(int d, int n, int B = 99) {
  Environment glob = Environment::global_env();
  IntegerVector init = glob[".Random.seed"];
  if (init.size() != 7 || init[0] != 10407)
    stop("Expected an L'Ecuyer-CMRG/Inversion/Rejection seed.");
  const u64 m1 = 4294967087ULL, m2 = 4294944443ULL;
  const u64 skip = 2ULL * (n + 1) * d;
  Matrix3 a1 = {{{0,1,0},{0,0,1},{m1-810728,1403580,0}}};
  Matrix3 a2 = {{{0,1,0},{0,0,1},{m2-1370589,0,527612}}};
  Matrix3 j1 = power(a1, skip, m1), j2 = power(a2, skip, m2);
  NumericMatrix y(d, B);
  for (int b = 0; b < B; b++) {
    GetRNGstate();
    long double sum = 0;
    for (int i = 0; i < d; i++) {
      y(i,b) = R::rnorm(0, 1);
      double square = y(i,b) * y(i,b);
      sum += square;
    }
    double v = R::rchisq(n - d + 1);
    PutRNGstate();
    double divisor = std::sqrt(double(sum) + v);
    for (int i = 0; i < d; i++) y(i,b) /= divisor;
    IntegerVector seed = glob[".Random.seed"];
    IntegerVector next = clone(seed);
    advance_state(j1, INTEGER(next) + 1, m1);
    advance_state(j2, INTEGER(next) + 4, m2);
    glob[".Random.seed"] = next;
  }
  return y;
}
