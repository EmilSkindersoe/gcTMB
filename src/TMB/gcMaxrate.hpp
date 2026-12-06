#include "gcfunctions.h"

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj

// density of the base distribution of a model at z (see gcbase); sh is the shape of the gamma base
template<class Type>
Type gcdens(int base, Type z, Type sh){
  switch (base){
  case 2:
    return exp(-z - exp(-z));
  case 3:
    return exp(z - exp(z));
  case 4:
    return dnorm(z, Type(0), Type(1), false);
  case 5:
    return dgamma(z, sh, Type(1), false);
  default:
    return exp(-z - 2 * logspace_add(Type(0), Type(-z)));
  }
}

// slope dG/dt of the curve without truncation, with asymptote 1, at time t (mod 1-6)
template<class Type>
Type gcslope(int mod, Type t, Type f2, Type f3, Type f5){
  int base = gcbase(mod);
  Type z = gcz(mod, t, f2, f3);
  Type dz = mod == 6 ? Type((f3 - 1) / f2) : (gclogtime(mod) ? Type(f3 / t) : Type(1 / f3));
  Type g;
  if (gcpowS(mod)){
    g = f5 * exp((f5 - 1) * gclogS(base, z, f3)) * gcdens(base, z, f3);
  } else {
    Type zs = z - gcshift(mod, f5);
    g = exp(gclogG(mod, z, f3, f5)) * gcpow(mod, f5) * gcdens(base, zs, f3) / exp(gclogF(base, zs, f3));
  }
  return g * dz;
}

// the root equation h(x) = 0 of the inflection point of the asymmetric curves (mod 2, 4, 5, 6, see
// maxrate0 in R), and its derivative in x
template<class Type>
Type gcinflh(int mod, Type x, Type f3, Type a, bool deriv){
  switch (mod){
  case 2: {
    // gompertz: w = exp(-z), (w - 1)(1 - exp(-w)) - (a - 1) w exp(-w)
    Type e = exp(-x);
    if (!deriv) return (x - 1) * (1 - e) - (a - 1) * x * e;
    return (1 - e) + (x - 1) * e - (a - 1) * (1 - x) * e;
  }
  case 4: {
    // weibull: s, (a - 1) s / (exp(s) - 1) - s + 1 - 1 / f3
    Type em = exp(x) - 1;
    if (!deriv) return (a - 1) * x / em - x + 1 - 1 / f3;
    return (a - 1) * (em - x * exp(x)) / (em * em) - 1;
  }
  case 5: {
    // normal: z, (a - 1) phi(z) / Phi(z) - z
    Type lam = dnorm(x, Type(0), Type(1), false) / pnorm(x);
    if (!deriv) return (a - 1) * lam - x;
    return -(a - 1) * lam * (x + lam) - 1;
  }
  default: {
    // gamma with shape k = f3: x, (a - 1) p(x) / P(x) + (k - 1) / x - 1
    Type p = dgamma(x, f3, Type(1), false);
    Type P = pgamma(x, f3);
    if (!deriv) return (a - 1) * p / P + (f3 - 1) / x - 1;
    Type dp = p * ((f3 - 1) / x - 1);
    return (a - 1) * (dp / P - (p / P) * (p / P)) - (f3 - 1) / (x * x);
  }
  }
}

// time of the maximum growth rate (tmax), the maximum growth rate (rate) and the fraction of the
// asymptote reached at tmax (fraction) of a growth curve, as maxrateR in R, for use with
// MakeADFun(..., ADreport=TRUE): fn() returns the three, gr() their Jacobian w.r.t. the linear
// predictors b1-b5, by automatic differentiation. The inflection points that are roots of an equation
// (gompertz, weibull, normal and gamma with an asymmetry) are found in R (x0, in double precision);
// two Newton steps from there on the tape give the derivatives of the implicit function. branch, from
// R: 0 the inflection point of the curve without truncation, 1 of a truncated curve after its
// threshold (rescaled by 1 / S(z4)), 2 just after the threshold (tmax = b4), 3 chapmanrichards
// without an inflection point (b3 = 1: the rate b1 b2 at t = 0)
template<class Type>
Type gcMaxrate(objective_function<Type>* obj) {
  DATA_INTEGER(mod);
  DATA_INTEGER(b1rate);   // 1: b1 is the maximum growth rate instead of the asymptote
  DATA_IVECTOR(lnk);      // links of b1-b5, as in gcTime
  DATA_INTEGER(branch);
  DATA_SCALAR(x0);        // root of the inflection equation, for mod 2, 4, 5, 6
  PARAMETER_VECTOR(b);    // linear predictors of b1-b5

  Type f1 = linkinv(lnk(0), b(0));
  Type f2 = linkinv(lnk(1), b(1));
  Type f3 = linkinv(lnk(2), b(2));
  Type f4 = linkinv(lnk(3), b(3));
  Type f5 = linkinv(lnk(4), b(4));
  // time, fraction and rate of the curve with asymptote 1 (for preecebaines: of the curve itself)
  Type tm, G, r;
  if (mod == 7){
    tm = Type(0); G = Type(0); r = Type(1);
  } else if (mod == 11){
    // preecebaines: the larger root w of b^2 w^2 - (a^2 - 4ab + b^2) w + a^2 = 0, u = log(w) / (b - a)
    Type lo = CppAD::CondExpLt(f4, f5, f4, f5);
    Type hi = CppAD::CondExpLt(f4, f5, f5, f4);
    Type k = lo * lo - 4 * lo * hi + hi * hi;
    Type w = (k + sqrt(k * k - 4 * lo * lo * hi * hi)) / (2 * hi * hi);
    Type u = log(w) / (hi - lo);
    Type e4 = exp(f4 * u), e5 = exp(f5 * u);
    tm = f2 + u;
    Type f = f1 - 2 * (f1 - f3) / (e4 + e5);
    G = f / f1;
    r = 2 * (f1 - f3) * (f4 * e4 + f5 * e5) / ((e4 + e5) * (e4 + e5));
  } else if (mod == 8){
    // chapmanrichards: at log(f3) / f2, or at t = 0 without an inflection point
    if (branch == 3){
      tm = Type(0); G = Type(0); r = f2;
    } else {
      tm = log(f3) / f2;
      G = exp(f3 * log(1 - 1 / f3));
      r = f2 * exp((f3 - 1) * log(1 - 1 / f3));
    }
  } else if (mod == 10){
    // korf: at (f2 / f3)^(1 / (f3 - 1))
    tm = exp(log(f2 / f3) / (f3 - 1));
    G = exp(-f3 / (f3 - 1));
    r = f3 * G / tm;
  } else if (mod == 9 || mod == 12){
    // beta: at f2
    Type D = f3 - f4;
    Type d = (f3 - f2) / D;
    tm = f2;
    G = 2 * exp(log(1 - d) / d);
    r = (1 + 1 / d) * exp((1 / d - 1) * log(1 - d)) / D;
  } else if (mod == 1){
    // logistic, Richards: at z = 0
    tm = f2;
    G = exp(-log(1 + f5) / f5);
    r = exp(-(1 + f5) / f5 * log(1 + f5)) / f3;
  } else if (mod == 3){
    // hill: v = (f2 / t)^f3 = (f3 + 1) / (f3 f5 - 1)
    Type v = (f3 + 1) / (f3 * f5 - 1);
    tm = f2 * exp(-log(v) / f3);
    G = exp(-f5 * log(1 + v));
    r = f3 * f5 * v * exp((-f5 - 1) * log(1 + v)) / tm;
  } else {
    // gompertz, weibull, normal and gamma: Newton steps from the root x0
    Type x = Type(x0);
    if (branch != 2){
      for (int i = 0; i < 2; i++) x = x - gcinflh(mod, x, f3, f5, false) / gcinflh(mod, x, f3, f5, true);
    }
    switch (mod){
    case 2: {
      Type S = 1 - exp(-x);
      tm = f2 - f3 * log(x);
      G = 1 - exp(f5 * log(S));
      r = f5 * exp((f5 - 1) * log(S)) * x * exp(-x) / f3;
      break;
    }
    case 4: {
      Type cc = (f3 - 1) / f3;
      tm = f2 * exp(log(x / cc) / f3);
      Type E = 1 - exp(-x);
      G = exp(f5 * log(E));
      r = f3 * f5 * x * exp(-x) * exp((f5 - 1) * log(E)) / tm;
      break;
    }
    case 5: {
      Type lP = log(pnorm(x));
      tm = f2 + f3 * x;
      G = exp(f5 * lP);
      r = f5 * exp((f5 - 1) * lP) * dnorm(x, Type(0), Type(1), false) / f3;
      break;
    }
    default: {
      Type lP = log(pgamma(x, f3));
      tm = x * f2 / (f3 - 1);
      G = exp(f5 * lP);
      r = f5 * exp((f5 - 1) * lP) * dgamma(x, f3, Type(1), false) * (f3 - 1) / f2;
    }
    }
  }
  // truncated at the threshold f4: rescaled by 1 / S(z4) after it, or growing fastest just after it
  if (mod <= 6 && (branch == 1 || branch == 2)){
    Type S4 = exp(gclogS4(mod, f2, f3, f4, f5));
    if (branch == 1){
      r = r / S4;
      G = 1 - (1 - G) / S4;
    } else {
      tm = f4;
      r = gcslope(mod, f4, f2, f3, f5) / S4;
      G = Type(0);
    }
  }
  // the rate and fraction of preecebaines are of the curve itself; the others scale by the asymptote,
  // which is b1 / r for b1 as the maximum growth rate
  Type rate = mod == 11 ? r : (b1rate == 1 ? f1 : Type(f1 * r));
  vector<Type> out(3);
  out(0) = tm;
  out(1) = rate;
  out(2) = G;
  ADREPORT(out);
  return 0;
}

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this
