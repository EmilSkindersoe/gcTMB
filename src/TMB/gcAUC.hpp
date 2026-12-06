#include "gcfunctions.h"

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj

// area under a growth curve between two times, by quadrature: the sum of the weights wq times the
// curve at the nodes tq (Gauss-Legendre nodes of panels between the breakpoints of the curve, set in
// R), for use with MakeADFun(..., ADreport=TRUE): fn() returns the area, gr() its gradient w.r.t.
// (b1-b5, u1-u5) by automatic differentiation
template<class Type>
Type gcAUC(objective_function<Type>* obj) {
  DATA_INTEGER(mod);
  DATA_INTEGER(trunc);    // 1: curve truncated at the threshold b4
  DATA_INTEGER(b1rate);   // 1: b1 is the maximum growth rate instead of the asymptote
  DATA_IVECTOR(lnk);      // links of b1-b5, as in gcTime
  DATA_VECTOR(tq);        // quadrature nodes
  DATA_VECTOR(wq);        // quadrature weights
  PARAMETER_VECTOR(b);    // b1-b5
  PARAMETER_VECTOR(u);    // random effects u1-u5, evaluated at zero

  vector<Type> eta = b + u;
  Type f2 = linkinv(lnk(1), eta(1));
  Type f3 = linkinv(lnk(2), eta(2));
  Type f4 = linkinv(lnk(3), eta(3));
  Type f5 = linkinv(lnk(4), eta(4));
  Type f1 = gcasym(b1rate, mod, trunc, linkinv(lnk(0), eta(0)), f2, f3, f4, f5);
  Type area = Type(0);
  for (int i = 0; i < tq.size(); i++) area += wq(i) * gcmean(mod, trunc, Type(tq(i)), f1, f2, f3, f4, f5);
  ADREPORT(area);
  return 0;
}

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this
