#include "gcfunctions.h"

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj

// correlation of residuals dt apart in time (CAR(1), 0 < rho < 1), or lag positions apart (AR(1), -1 < rho < 1,
// by repeated products, as rho may be negative)
template<class Type>
Type corlagcor(int cortype, Type rho, Type dt, int lag){
  if (cortype == 2) return exp(dt * log(rho));
  Type cr = 1;
  for (int k = 0; k < lag; k++) cr *= rho;
  return cr;
}

// coefficients a_1, ..., a_k from the partial autocorrelations r (the Durbin-Levinson recursion)
template<class Type>
vector<Type> pacf2coef(vector<Type> r){
  int k = r.size();
  vector<Type> a(k);
  for (int j = 0; j < k; j++){
    vector<Type> b(j);
    for (int i = 0; i < j; i++) b(i) = a(i) - r(j) * a(j - 1 - i);
    for (int i = 0; i < j; i++) a(i) = b(i);
    a(j) = r(j);
  }
  return a;
}

// autocorrelations at the lags 0, ..., maxlag of ARMA(p, q), e_t = sum phi_i e_{t-i} + a_t + sum theta_j a_{t-j},
// from the unconstrained parameters of nlme (the partial autocorrelations r = (exp(v) - 1)/(exp(v) + 1) of
// the autoregressive part, and of minus the moving average part, with theta = -coefficients(-r)). The
// autocovariances gamma_0, ..., gamma_p solve gamma_k - sum_i phi_i gamma_|k-i| = c_k, with
// c_k = sum_{j=k}^{q} theta_j psi_{j-k} (theta_0 = 1) and psi the weights of the MA(infinity) form; the
// higher lags follow by the recursion gamma_k = sum_i phi_i gamma_{k-i} + c_k (Brockwell and Davis 1991, 3.3)
template<class Type>
vector<Type> armaacf(vector<Type> v, int p, int maxlag){
  int q = v.size() - p;
  vector<Type> rp(p), rq(q);
  for (int i = 0; i < p; i++) rp(i) = (exp(v(i)) - Type(1)) / (exp(v(i)) + Type(1));
  for (int j = 0; j < q; j++) rq(j) = -(exp(v(p + j)) - Type(1)) / (exp(v(p + j)) + Type(1));
  vector<Type> phi = pacf2coef(rp);
  vector<Type> theta = -pacf2coef(rq);
  vector<Type> th(q + 1);
  th(0) = 1;
  for (int j = 0; j < q; j++) th(j + 1) = theta(j);
  vector<Type> psi(q + 1);
  for (int j = 0; j <= q; j++){
    psi(j) = th(j);
    for (int i = 1; i <= p && i <= j; i++) psi(j) += phi(i - 1) * psi(j - i);
  }
  int L = (maxlag > p) ? maxlag : p;
  vector<Type> c(L + 1);
  for (int k = 0; k <= L; k++){
    c(k) = 0;
    for (int j = k; j <= q; j++) c(k) += th(j) * psi(j - k);
  }
  vector<Type> g(L + 1);
  if (p == 0){
    for (int k = 0; k <= L; k++) g(k) = c(k);
  } else {
    matrix<Type> A(p + 1, p + 1);
    A.setZero();
    for (int k = 0; k <= p; k++){
      A(k, k) += Type(1);
      for (int i = 1; i <= p; i++) A(k, (k > i) ? k - i : i - k) -= phi(i - 1);
    }
    matrix<Type> Ai = atomic::matinv(A);
    for (int k = 0; k <= p; k++){
      g(k) = 0;
      for (int j = 0; j <= p; j++) g(k) += Ai(k, j) * c(j);
    }
    for (int k = p + 1; k <= L; k++){
      g(k) = c(k);
      for (int i = 1; i <= p; i++) g(k) += phi(i - 1) * g(k - i);
    }
  }
  vector<Type> out(maxlag + 1);
  for (int k = 0; k <= maxlag; k++) out(k) = g(k) / g(0);
  return out;
}

template<class Type>
Type gcTMB(objective_function<Type>* obj) {
  DATA_INTEGER(fam);
  DATA_INTEGER(mod);
  DATA_INTEGER(trunc);     // 1: curve truncated at the threshold b4
  DATA_INTEGER(b1rate);    // 1: b1 is the maximum growth rate instead of the asymptote
  DATA_IVECTOR(lnk);       // links of b1-b5: 1 = identity, 2 = inverse, 3 = log, 4 = logit
  DATA_IVECTOR(tnp);       // random effect terms: number of random coefficients per term
  DATA_IVECTOR(tnl);       // number of levels per term
  DATA_IVECTOR(tpar);      // parameter indices (0-4) of the random coefficients of all terms, concatenated
  DATA_IVECTOR(tzb);       // first column in Z (and Zp) of the design block of each random coefficient
  DATA_INTEGER(simre);     // simulate: 1 = new random effects, 0 = keep the fitted ones
  DATA_VECTOR(y);
  DATA_VECTOR(x);
  DATA_VECTOR(w);
  DATA_VECTOR(bn);
  DATA_MATRIX(X1);
  DATA_MATRIX(X2);
  DATA_MATRIX(X3);
  DATA_MATRIX(X4);
  DATA_MATRIX(X5);
  DATA_SPARSE_MATRIX(Z);   // design blocks of all terms, side by side: a column for each level, with the
                           // covariate of a random slope (1 for intercepts); zero columns without random effects
  DATA_VECTOR(xp);         // predictions (predict with se.fit): times, length zero otherwise
  DATA_MATRIX(Xp1);
  DATA_MATRIX(Xp2);
  DATA_MATRIX(Xp3);
  DATA_MATRIX(Xp4);
  DATA_MATRIX(Xp5);
  DATA_SPARSE_MATRIX(Zp);  // random effects of the fitted levels; zero rows for population predictions
  DATA_INTEGER(cortype);   // autocorrelation of the residuals within groups: 0 = none, 1 = AR(1), 2 = CAR(1),
                           // 3 = exponential, 4 = Gaussian, 5 = ARMA(p, q)
  DATA_IVECTOR(corprev);   // previous observation (zero-based) of the same group in time, -1 for the first; length n
  DATA_VECTOR(cordt);      // CAR(1): time since the previous observation of the group; length n
  DATA_IVECTOR(corlag);    // AR(1): lag (in positions) since the previous observation of the group; length n
  DATA_IVECTOR(corord);    // observations in an order with each after its previous one, for simulation;
                           // spatial structures: the observations of each group consecutive
  DATA_IVECTOR(corgsize);  // spatial structures (3 = exponential, 4 = Gaussian): number of observations per
                           // group, in the order of corord; length zero otherwise
  DATA_VECTOR(cordist);    // spatial structures: distance matrix of each group, by column, concatenated;
                           // ARMA (5): the lags in time (or positions), integers
  DATA_INTEGER(corp);      // ARMA: the order p of the autoregressive part (cor_par: p, then q parameters)
  // variance function (gaussian, lognormal): the sd of an observation is sigma g / sqrt(w), with g the
  // product of the components c = 0, ..., K - 1 (one, or several for varComb); K = 0 without
  DATA_IVECTOR(vartype);   // type of each component: 1 = varIdent, 2 = varPower, 3 = varConstPower,
                           // 4 = varExp, 5 = varPoly
  DATA_IVECTOR(varcovt);   // covariate of each component: 0 = varcov, 1 = fitted curve, 2 = growth rate
  DATA_MATRIX(varcov);     // covariate of the data; n x K
  DATA_IMATRIX(varstr);    // stratum (varIdent, 0 the reference) or level of the grouping factor; n x K
  DATA_IVECTOR(varng);     // number of strata or levels of each component
  DATA_IVECTOR(vardeg);    // degree of the polynomial of varPoly, 0 for the other components
  DATA_IVECTOR(varoff);    // offset of the parameters of each component in var_par
  DATA_VECTOR(varscale);   // scale s of the covariate of varPoly, a polynomial in (v - m)/s; 1 for the others
  DATA_VECTOR(varcenter);  // centre m of the covariate of varPoly; 0 for the others
  DATA_INTEGER(scores);    // 1: ADREPORT the contributions nlli of the observations to the negative
                           // log-likelihood, for the scores of the sandwich covariance (setvcov)
  PARAMETER_VECTOR(b1);
  PARAMETER_VECTOR(b2);
  PARAMETER_VECTOR(b3);
  PARAMETER_VECTOR(b4);
  PARAMETER_VECTOR(b5);
  PARAMETER_VECTOR(u);     // length zero without random effects
  PARAMETER_VECTOR(theta); // length zero without random effects
  PARAMETER(log_sigma);    // log sd (gaussian; of log(y) for lognormal), precision (beta, betabinomial), size (nbinom2) or dispersion (nbinom1);
                           // mapped (fixed) for poisson and binomial
  PARAMETER_VECTOR(var_par); // variance function, unconstrained as in nlme, the components one after the
                           // other: varIdent log ratios of the strata 1, ..., varng - 1; varPower the power
                           // of each level; varConstPower the log constant of each level, then the power of
                           // each level; varExp the exponent of each level; varPoly the coefficient of v of
                           // each level, then of v^2, ..., up to v^degree, for (v - m)/s (see varscale); length zero without
  PARAMETER_VECTOR(cor_par); // autocorrelation on the unconstrained scale of nlme: log((1 + rho)/(1 - rho)) for AR(1),
                           // log(rho/(1 - rho)) for CAR(1), log(range) and logit(nugget) for the spatial
                           // structures (without nugget: length 1); mapped (fixed) without autocorrelation

  Type phi = exp(log_sigma);
  // correlated residuals (gaussian, and log(y) for lognormal): stationary, with the marginal standard
  // deviation sigma g/sqrt(w) (g of the variance function) and the correlation rho^dt between observations dt apart in time within a group
  // (AR(1), CAR(1)), or (1 - nugget) exp(-d/range) (exponential) or (1 - nugget) exp(-(d/range)^2)
  // (Gaussian) between observations a distance d apart
  bool correlated = (cortype > 0) && (fam == 1 || fam == 8);
  bool spatial = (cortype >= 3);
  Type rho = 0, range = 1, nugget = 0;
  if (cortype == 1) rho = (exp(cor_par(0)) - Type(1)) / (exp(cor_par(0)) + Type(1));
  if (cortype == 2) rho = Type(1) / (Type(1) + exp(-cor_par(0)));
  // ARMA(p, q): the autocorrelations at the lags 0, ..., the largest lag of a group
  vector<Type> acf(1);
  acf(0) = 1;
  if (cortype == 5){
    int maxlag = 0;
    for (int k = 0; k < cordist.size(); k++){
      int lg = (int) floor(asDouble(cordist(k)) + 0.5);
      if (lg > maxlag) maxlag = lg;
    }
    acf = armaacf(cor_par, corp, maxlag);
  }
  if (spatial && cortype != 5){
    range = exp(cor_par(0));
    if (cor_par.size() > 1) nugget = Type(1) / (Type(1) + exp(-cor_par(1)));
  }
  if (correlated && !spatial) ADREPORT(rho);
  if (fam == 1 || fam == 8){
    Type sigma = phi;
    ADREPORT(sigma);
  }
  if (fam == 4){
    ADREPORT(phi);
  }

  Type nll = 0;
  int n = y.size();
  // contribution of each observation to the negative log-likelihood (the multivariate normal density
  // of a group of a spatial structure: at its first observation); the random effects are in nll
  vector<Type> nlli(n);
  nlli.setZero();

  // random effects: column k of Zu is added to the linear predictor of b(k+1)
  // term t has tnl(t) levels and tnp(t) random coefficients (intercepts or slopes) of the parameters
  // tpar, with design blocks at columns tzb of Z, correlated within a term and independent between terms
  matrix<Type> Zu(n, 5);
  Zu.setZero();
  // simulated random effects (the fitted ones for simre = 0), in the order of u, and means
  vector<Type> usim(u.size());
  vector<Type> fsim(n);
  int nt = tnp.size();
  if (nt > 0){
    int ncorr = 0;
    for (int t = 0; t < nt; t++) ncorr += tnp(t)*tnp(t);
    vector<Type> corr(ncorr);

    int uoff = 0, toff = 0, poff = 0, coff = 0;
    for (int t = 0; t < nt; t++){
      int np = tnp(t);
      int nl = tnl(t);
      vector<Type> ut = u.segment(uoff, nl*np);
      vector<int> dim(2);
      dim << nl, np;
      array<Type> U(ut, dim);

      vector<Type> logsd = theta.segment(toff, np);
      vector<Type> corr_transf = theta.segment(toff + np, np*(np-1)/2);
      vector<Type> sd = exp(logsd);
      density::UNSTRUCTURED_CORR_t<Type> nldens(corr_transf);
      density::VECSCALE_t<density::UNSTRUCTURED_CORR_t<Type> > scnldens = density::VECSCALE(nldens, sd);

      for (int j = 0; j < nl; j++){
        nll += scnldens(U.transpose().col(j));
      }

      // new random effects for each level
      SIMULATE {
        if (simre == 1){
          vector<Type> uj(np);
          for (int j = 0; j < nl; j++){
            scnldens.simulate(uj);
            for (int k = 0; k < np; k++) U(j, k) = uj(k);
          }
        }
        for (int k = 0; k < np; k++){
          for (int j = 0; j < nl; j++) usim(uoff + j + k*nl) = U(j, k);
        }
      }

      matrix<Type> ct = nldens.cov();
      for (int l = 0; l < np; l++){
        for (int k = 0; k < np; k++) corr(coff + k + l*np) = ct(k, l);
      }

      for (int k = 0; k < np; k++){
        vector<Type> Zuk = Z.middleCols(tzb(poff + k), nl) * U.col(k).matrix();
        Zu.col(tpar(poff + k)) += Zuk.matrix();
      }

      uoff += nl*np;
      toff += np + np*(np-1)/2;
      poff += np;
      coff += np*np;
    }
    ADREPORT(corr);
  }

  vector<Type> Xb1 = X1 * b1;
  vector<Type> Xb2 = X2 * b2;
  vector<Type> Xb3 = X3 * b3;
  vector<Type> Xb4 = X4 * b4;
  vector<Type> Xb5 = X5 * b5;

  // variance function: g = the product of the components, each the ratio of the stratum (varIdent),
  // |v|^power (varPower), const + |v|^power (varConstPower), exp(expon v) (varExp) or the polynomial
  // 1 + d1 v + ... + dk v^k (varPoly), v a covariate, the fitted curve or its growth rate (central
  // difference). The likelihood of varPoly is zero (nll infinite) where its polynomial is 0 or below.
  bool hasvar = (vartype.size() > 0) && (fam == 1 || fam == 8);
  vector<Type> gv(n);
  gv.fill(Type(1));

  Type f;
  vector<Type> fv(n);
  for (int i = 0; i < n; i++){
    Type f2 = linkinv(lnk(1), Type(Xb2(i) + Zu(i, 1)));
    Type f3 = linkinv(lnk(2), Type(Xb3(i) + Zu(i, 2)));
    Type f4 = linkinv(lnk(3), Type(Xb4(i) + Zu(i, 3)));
    Type f5 = linkinv(lnk(4), Type(Xb5(i) + Zu(i, 4)));
    Type f1 = gcasym(b1rate, mod, trunc, linkinv(lnk(0), Type(Xb1(i) + Zu(i, 0))), f2, f3, f4, f5);
    f = gcmean(mod, trunc, x(i), f1, f2, f3, f4, f5);
    fv(i) = f;
    if (hasvar){
      for (int c = 0; c < vartype.size(); c++){
        int k = varstr(i, c);
        int o = varoff(c);
        int G = varng(c);
        int vt = vartype(c);
        Type gc = Type(1);
        if (vt == 1){
          if (k > 0) gc = exp(var_par(o + k - 1));
        } else {
          Type v = varcov(i, c);
          if (varcovt(c) == 1) v = f;
          if (varcovt(c) == 2){
            Type h = Type(1e-5) * (Type(1) + fabs(x(i)));
            v = (gcmean(mod, trunc, Type(x(i) + h), f1, f2, f3, f4, f5) - gcmean(mod, trunc, Type(x(i) - h), f1, f2, f3, f4, f5)) / (Type(2) * h);
          }
          // |v|^power where v = 0 (e.g. a truncated curve at its start): 0 for a power other than 0,
          // 1 for the power 0 (0^0), with finite derivatives; exp(power log|v|) would give NaN there
          // (0 * log 0)
          Type av = fabs(v);
          Type pos = CppAD::CondExpGt(av, Type(0), Type(1), Type(0));
          Type lav = log(CppAD::CondExpGt(av, Type(0), av, Type(1)));
          if (vt == 2){
            Type pw = var_par(o + k);
            gc = pos * exp(pw * lav) + (Type(1) - pos) * CppAD::CondExpEq(pw, Type(0), Type(1), Type(0));
          }
          if (vt == 3){
            Type pw = var_par(o + G + k);
            gc = exp(var_par(o + k)) + pos * exp(pw * lav) + (Type(1) - pos) * CppAD::CondExpEq(pw, Type(0), Type(1), Type(0));
          }
          if (vt == 4) gc = exp(var_par(o + k) * v);
          if (vt == 5){
            Type pv = Type(1);
            Type vj = Type(1);
            Type vs = (v - varcenter(c)) / varscale(c);
            for (int j = 0; j < vardeg(c); j++){
              vj *= vs;
              pv += var_par(o + j * G + k) * vj;
            }
            // the barrier: an infinite negative log-likelihood where the polynomial is 0 or below
            nlli(i) += CppAD::CondExpLe(pv, Type(0), Type(INFINITY), Type(0));
            gc = CppAD::CondExpGt(pv, Type(0), pv, Type(1));
          }
        }
        gv(i) *= gc;
      }
    }
    if (!correlated){
      nlli(i) += -w(i) * loglik(fam, y(i), f, bn(i), Type(phi * gv(i)));
      SIMULATE {
        y(i) = simobs(fam, f, bn(i), Type(phi * gv(i)));
      }
    }
    SIMULATE {
      fsim(i) = f;
    }
  }

  if (correlated && spatial){
    // standardised residuals r as below, multivariate normal within each group with the correlation
    // matrix of the distances between its observations; observations with weight zero are left out
    vector<Type> r(n);
    for (int i = 0; i < n; i++){
      if (w(i) <= 0){
        r(i) = 0;
      } else {
        Type e = (fam == 8) ? Type(log(y(i)) - log(fv(i))) : Type(y(i) - fv(i));
        r(i) = e * sqrt(w(i)) / (phi * gv(i));
        // the Jacobian of the standardisation, and of the log for lognormal
        nlli(i) -= Type(0.5) * log(w(i)) - log(phi * gv(i));
        if (fam == 8) nlli(i) += log(y(i));
      }
    }
    vector<Type> rs(n);
    SIMULATE {
      for (int i = 0; i < n; i++) rs(i) = rnorm(Type(0), Type(1));
    }
    int off = 0, doff = 0;
    for (int g = 0; g < corgsize.size(); g++){
      int m = corgsize(g);
      if (m == 1){
        // a single observation: standard normal, without a 1 x 1 correlation matrix (its residual
        // was drawn above for simulation)
        nlli(corord(off)) -= dnorm(r(corord(off)), Type(0), Type(1), true);
        off += 1;
        doff += 1;
        continue;
      }
      matrix<Type> R(m, m);
      vector<Type> rg(m);
      for (int a = 0; a < m; a++){
        rg(a) = r(corord(off + a));
        for (int b = 0; b < m; b++){
          if (a == b){
            R(a, b) = 1;
          } else {
            if (cortype == 5){
              R(a, b) = acf((int) floor(asDouble(cordist(doff + a + b*m)) + 0.5));
            } else {
              Type d = cordist(doff + a + b*m) / range;
              Type k = (cortype == 3) ? Type(exp(-d)) : Type(exp(-d*d));
              R(a, b) = (Type(1) - nugget) * k;
            }
          }
        }
      }
      density::MVNORM_t<Type> mvn(R);
      nlli(corord(off)) += mvn(rg);
      SIMULATE {
        vector<Type> sg = mvn.simulate();
        for (int a = 0; a < m; a++) rs(corord(off + a)) = sg(a);
      }
      off += m;
      doff += m*m;
    }
    SIMULATE {
      for (int i = 0; i < n; i++){
        Type wi = (w(i) > 0) ? w(i) : Type(1);
        Type e = rs(i) * phi * gv(i) / sqrt(wi);
        y(i) = (fam == 8) ? Type(fv(i) * exp(e)) : Type(fv(i) + e);
      }
    }
  }

  if (correlated && !spatial){
    // standardised residuals r = (g(y) - g(f)) sqrt(w)/sigma, g the identity (gaussian) or log
    // (lognormal), with precision weights w; within a group in time, r given the previous residual is
    // normal with mean cr r_prev and variance 1 - cr^2, cr = rho^dt (the Markov property of AR(1)).
    // Observations with weight zero are not in the chains and do not contribute.
    // all residuals first: the previous observation of a group may come later in the data
    vector<Type> r(n);
    for (int i = 0; i < n; i++){
      if (w(i) <= 0){
        r(i) = 0;
      } else {
        Type e = (fam == 8) ? Type(log(y(i)) - log(fv(i))) : Type(y(i) - fv(i));
        r(i) = e * sqrt(w(i)) / (phi * gv(i));
      }
    }
    for (int i = 0; i < n; i++){
      if (w(i) <= 0) continue;
      int p = corprev(i);
      Type ld;
      if (p < 0){
        ld = dnorm(r(i), Type(0), Type(1), true);
      } else {
        Type cr = corlagcor(cortype, rho, cordt(i), corlag(i));
        ld = dnorm(r(i), cr * r(p), sqrt(Type(1) - cr*cr), true);
      }
      // density of y: the Jacobian of the standardisation, and of the log for lognormal
      ld += Type(0.5) * log(w(i)) - log(phi * gv(i));
      if (fam == 8) ld -= log(y(i));
      nlli(i) -= ld;
    }
    SIMULATE {
      vector<Type> rs(n);
      rs.setZero();
      for (int k = 0; k < n; k++){
        int i = corord(k);
        int p = corprev(i);
        if (p < 0 || w(i) <= 0){
          rs(i) = rnorm(Type(0), Type(1));
        } else {
          Type cr = corlagcor(cortype, rho, cordt(i), corlag(i));
          rs(i) = cr * rs(p) + sqrt(Type(1) - cr*cr) * rnorm(Type(0), Type(1));
        }
        Type wi = (w(i) > 0) ? w(i) : Type(1);
        Type e = rs(i) * phi * gv(i) / sqrt(wi);
        y(i) = (fam == 8) ? Type(fv(i) * exp(e)) : Type(fv(i) + e);
      }
    }
  }
  nll += nlli.sum();
  if (scores == 1) ADREPORT(nlli);
  REPORT(gv);
  SIMULATE {
    REPORT(y);
    REPORT(usim);
    REPORT(fsim);
  }

  // mean at the times xp, for standard errors of the predictions by the delta method; with the
  // optional data pderiv = 1 or 2 its first or second derivative in time (predict with deriv)
  int pderiv = 0;
  {
    SEXP pdv = getListElement(TMB_OBJECTIVE_PTR -> data, "pderiv");
    if (!Rf_isNull(pdv)) pderiv = Rf_asInteger(pdv);
  }
  // optional data pdmu = 1: the derivatives dmu of the predictions for the delta method in R, below
  int pdmu = 0;
  {
    SEXP pdv = getListElement(TMB_OBJECTIVE_PTR -> data, "pdmu");
    if (!Rf_isNull(pdv)) pdmu = Rf_asInteger(pdv);
  }
  int npred = xp.size();
  if (npred > 0){
    matrix<Type> Zup(npred, 5);
    Zup.setZero();
    int uoff = 0, poff = 0;
    for (int t = 0; t < nt; t++){
      int np = tnp(t);
      int nl = tnl(t);
      for (int k = 0; k < np; k++){
        vector<Type> uk = u.segment(uoff + k*nl, nl);
        vector<Type> Zuk = Zp.middleCols(tzb(poff + k), nl) * uk.matrix();
        Zup.col(tpar(poff + k)) += Zuk.matrix();
      }
      uoff += nl*np;
      poff += np;
    }
    vector<Type> Xpb1 = Xp1 * b1;
    vector<Type> Xpb2 = Xp2 * b2;
    vector<Type> Xpb3 = Xp3 * b3;
    vector<Type> Xpb4 = Xp4 * b4;
    vector<Type> Xpb5 = Xp5 * b5;
    vector<Type> mu(npred);
    mu.setZero();
    // with pdmu, the predictions are only needed at double precision: none on the tapes
    for (int i = 0; i < npred && !(pdmu == 1 && !isDouble<Type>::value); i++){
      Type f2 = linkinv(lnk(1), Type(Xpb2(i) + Zup(i, 1)));
      Type f3 = linkinv(lnk(2), Type(Xpb3(i) + Zup(i, 2)));
      Type f4 = linkinv(lnk(3), Type(Xpb4(i) + Zup(i, 3)));
      Type f5 = linkinv(lnk(4), Type(Xpb5(i) + Zup(i, 4)));
      Type f1 = gcasym(b1rate, mod, trunc, linkinv(lnk(0), Type(Xpb1(i) + Zup(i, 0))), f2, f3, f4, f5);
      if (pderiv == 0){
        mu(i) = gcmean(mod, trunc, xp(i), f1, f2, f3, f4, f5);
      } else {
        // the derivative of the curve in time by automatic differentiation of gcmean, on a tape of
        // its own: the time and the parameters as its variables, so that the derivative is a
        // function of the parameters for the delta method
        vector<Type> a(6);
        a << xp(i), f1, f2, f3, f4, f5;
        gcmeanfun<Type> F(mod, trunc, bool(asDouble(xp(i)) > 0));
        mu(i) = (pderiv == 1) ? Type(autodiff::gradient(F, a)(0)) : Type(autodiff::hessian(F, a)(0, 0));
      }
    }
    REPORT(mu);
    // with the optional data pdmu = 1, at double precision only: dmu, the derivatives of each
    // prediction with respect to the linear predictors of b1-b5 (a row for each prediction), from which
    // R gets the standard errors by the delta method; then mu is not ADREPORTed, as sdreport would
    // take a sweep of the whole tape for each prediction
    if (pdmu == 1){
      if (isDouble<Type>::value){
        matrix<double> dmu(npred, 5);
        vector<int> lk = lnk;
        for (int i = 0; i < npred; i++){
          vector<double> e(5);
          e(0) = asDouble(Xpb1(i) + Zup(i, 0));
          e(1) = asDouble(Xpb2(i) + Zup(i, 1));
          e(2) = asDouble(Xpb3(i) + Zup(i, 2));
          e(3) = asDouble(Xpb4(i) + Zup(i, 3));
          e(4) = asDouble(Xpb5(i) + Zup(i, 4));
          gcetafun G(mod, trunc, b1rate, pderiv, lk, asDouble(xp(i)));
          vector<double> g = autodiff::gradient(G, e);
          for (int k = 0; k < 5; k++) dmu(i, k) = g(k);
        }
        REPORT(dmu);
      }
    } else ADREPORT(mu);
  }
  return nll;
}

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this
