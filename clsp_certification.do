* CERTIFICATION FILE for clsp 2.0.0
* (reference values computed with pyclsp 5.0.0 at alpha = 1)
version 16.0
clear all
set more off

* ap_zd: AP 2 x 2 with a zero diagonal (soft model rows)
matrix b1 = (10.0 \ 20.0 \ 15.0 \ 15.0)
quietly clsp ap, b(b1) m(2) p(2) zerodiagonal
matrix z_ref = (-1.666666666666667 \ 12.499999999999996 \ 17.5 \  ///
    1.6666666666666703)
assert mreldif(e(z), z_ref) < 1e-7
matrix zhat_ref = (-1.666666666666667 \ 12.499999999999996 \ 17.5 \  ///
    1.6666666666666703)
assert mreldif(e(zhat), zhat_ref) < 1e-7
assert e(rank) == 4
assert reldif(e(kappaA), 3.2255049266776945) < 1e-8
assert abs(e(residual) - 2.886751345948128) < 1e-7 * 2.886751345948128
assert "`e(step1)'" == "converged"
assert e(n_fixed) == 0

* ap_bounded: AP 3 x 4 with 2 known cells and 0 <= x <= 1.3
matrix b2 = (4.0 \ 6.0 \ 4.0 \ 3.0 \ 3.0 \ 4.0 \ 4.0 \ 1.4 \ 2.7)
mata: st_matrix("M2", I(12)[(1,7),.])
quietly clsp ap, b(b2) m(3) p(4) model(M2) lowerbound(0) upperbound(1.3)
matrix z_ref = (1.3 \ 0.29999999999999616 \ 1.2666666666666644 \  ///
    1.2666666666666666 \ 1.3 \ 1.3 \ 1.3 \ 1.3 \ 0.2666666666666707 \  ///
    1.2666666666666608 \ 1.3 \ 1.3)
assert mreldif(e(z), z_ref) < 1e-7
assert e(rank) == 8
assert reldif(e(kappaA), 4.541211137538452) < 1e-8
assert abs(e(residual) - 1.648231375343482) < 1e-7 * 1.648231375343482
assert "`e(step1)'" == "converged"
assert e(n_fixed) == 7

* general_signed: 4 constraint rows, 2 signed slacks, scale and
* -0.5 <= x <= 0.5
matrix b3 = (1.4215233046958706 \ 0.1676147113912871 \  ///
    0.05798804780838524 \ 1.4093200453609402)
matrix C3 = ( ///
    -1.2845077012756871, 0.48034489601636315, -0.5025179225702057, ///
    1.2962369708153316, -0.8684669668602986 \  ///
    1.6795007751046502, -0.2327994873325264, -0.06683461627538188, ///
    -0.4596174468805437, -0.15544917728804994 \  ///
    -0.28453330201297, 1.0313905113962327, 0.265905822844194, ///
    -0.0637040464640801, 0.003361841595721128 \  ///
    -0.6847318872758229, 1.898569382283777, 0.07304017675745032, ///
    1.3327682738044462, 0.21193392149368132)
matrix S3 = (1.0, 0.0 \ 0.0, 1.0 \ 0.0, 0.0 \ 0.0, 0.0)
quietly clsp general, b(b3) c(C3) s(S3) slacksign scale lowerbound(-0.5) ///
    upperbound(0.5)
matrix z_ref = (-0.49999999999999994 \ 0.1520844191000698 \ -0.5 \ 0.5 \  ///
    0.5 \ 0.24107251631707635 \ 1.316886277687979)
assert mreldif(e(z), z_ref) < 1e-7
assert e(rank) == 4
assert reldif(e(kappaA), 5.889919030598914) < 1e-8
assert abs(e(residual) - 0.08878129330834988) < 1e-7
assert "`e(step1)'" == "converged"
assert e(n_fixed) == 4

* sample (if, in and missing values select the rows passed to pyclsp)
clear
quietly set obs 4
generate double c4 = 1
generate double b4 = cond(_n <= 2, 1, 100)
quietly clsp general if _n <= 2, c(c4) b(b4)
assert e(N) == 2 & abs(el(e(x), 1, 1) - 1) < 1e-12
quietly replace b4 = . in 3/4
quietly clsp general, c(c4) b(b4)
assert e(N) == 2 & abs(el(e(x), 1, 1) - 1) < 1e-12
clear

* model_only (no rows of C; estat corr leaves e(rmsa) missing)
matrix M5 = (1, 0 \ 0, 1)
matrix b5 = (1 \ 2)
quietly clsp general, model(M5) b(b5)
matrix x_ref = (1 \ 2)
assert mreldif(e(x), x_ref) < 1e-12
quietly estat corr
assert e(rmsa) == .

* errors (an unknown option, an invalid cvxopt())
matrix C6 = (1, 2)
matrix b6 = (5)
capture clsp general, c(C6) b(b6) auditbogus
assert _rc == 198
capture clsp general, c(C6) b(b6) alpha(0.5) cvxopt(max_iter=)
assert _rc == 198
di as res _n "clsp: all certification checks passed"
