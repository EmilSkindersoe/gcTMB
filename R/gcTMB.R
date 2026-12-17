#' Fit a growth curve
#'
#' Fits a nonlinear growth curve over time by maximum likelihood with the Template Model Builder
#' (TMB), optionally with covariates on the parameters and random effects, which are integrated out by
#' the Laplace approximation.
#'
#' @param form Formula, with the names of the response and the explanatory variable x, e.g. \code{weight ~ day}. x is usually time, but can be any variable along which the response grows towards an asymptote, e.g. the diameter of trees in a height-diameter model \code{height ~ dbh}.
#' @param fform Formula, list of formulas, or NULL. Fixed effects for the model parameters: a formula of the form b1 + b2 ~ Treatment, or a list of such formulas, e.g. list(b1 ~ Treatment, b2 ~ Treatment + Site). Parameters not listed have a single intercept (~ 1); NULL (default) gives every parameter a single intercept, one curve for all the data. A list of five right-hand side formulas, one for each of b1-b5 (X1 = ~ 1, ..., X5 = ~ 1), is also accepted.
#' @param rform Formula, list of formulas, or NULL. Random effects: a formula of the form b1 + b2 ~ 1 | ID for random intercepts, or b1 ~ x | ID for random intercepts and slopes in a covariate x, or a list of such formulas, e.g. list(b1 + b2 ~ 1 | ID, b1 ~ 1 | site). The random effects within a formula are correlated across the listed parameters and their intercepts and slopes; different formulas and the levels of nested factors (1 | site/ID) are independent terms. With a double bar, all the random coefficients of the formula are independent, across the parameters as well as their intercepts and slopes: b1 + b2 ~ 1 || ID is list(b1 ~ 1 | ID, b2 ~ 1 | ID), a diagonal covariance matrix as random=pdDiag(b1 + b2 ~ 1) in nlme. A list of formulas combines the two into a block-diagonal covariance matrix: list(b1 + b2 ~ 1 | ID, b3 ~ 1 | ID) gives correlated random effects of b1 and b2, and a random effect of b3 independent of both, as random=pdBlocked(list(pdSymm(b1 + b2 ~ 1), pdSymm(b3 ~ 1))) in nlme. The random slopes of a parameter usually go with a fixed effect of the covariate in fform. NULL (default) for no random effects.
#' @param data Data frame. Observations with missing values in the variables of the model or in the weights are left out.
#' @param start Numeric vector, list or NULL. Starting values for each model coefficient. NA entries are replaced by the starting values of \code{\link{gcTMBstart}}, and NULL (default) uses them for all coefficients; with covariates in fform, the coefficients of the covariates without a starting value are computed from starting values within each combination of the covariates (see \code{\link{gcTMBstart}}), and 0 for them gives the pooled starting values of all the data. Alternatively, a vector named by parameter, e.g. c(b1=10), gives the same starting value to all coefficients of each named parameter. A list gives starting values of the other parameters too, with the components \code{fixef} (the coefficients, as the numeric vector above), \code{VarCorr} (covariance matrices of the random effects, named by the terms as returned by \code{\link{VarCorr}}, or a single matrix for one term; nested random effects, e.g. \code{rform=b1 ~ 1 | Block/Plant}, are two terms with a matrix each, \code{VarCorr=list("Plant:Block"=..., Block=...)}; NA entries, and the correlations of a matrix with NA entries, start from the data) and \code{sigma} (the residual standard deviation, or the dispersion of the other families), e.g. \code{start=list(fixef=c(b1=100), sigma=2)}; the components not given start from the data. A start list has only these three components: the components \code{correlation} and \code{variance} of \code{fit$startvalues} are ignored, as the correlation structure and the variance function start from their \code{value} (see \code{\link{corAR1}} and \code{\link{varFunc}}). \code{\link{update.gcTMB}} with \code{startfrom="fit"} gives such a list from a fit.
#' @param fix Logical vector or NULL. One entry for each model coefficient. If TRUE, a model coefficient is fixed to its value in start. Alternatively, a vector named by parameter, e.g. c(b1=TRUE), fixes all coefficients of the named parameters; their values must then be given in start, e.g. start=c(b1=10). NULL (default) fixes only the parameters that are fixed by default. The threshold (start of growth) b4 and the asymmetry b5 are fixed by default, at b4 = 0 (the curve starts at zero at t = 0) and b5 = 1 (the symmetric curve) unless given in start; so is the intercept b4 of the chapmanrichards and korf models, at the breast height of 1.3, while the rates b4 and b5 of the preecebaines model are estimated; fix=c(b4=FALSE) or fix=c(b5=FALSE), or an unnamed fix vector, estimates them. Without truncation, b4 is not used and always fixed, at 0 unless given in start. Covariates in fform of a parameter fixed by name or by default are ignored, with a warning: the coefficients of the covariates are fixed at zero (not at the value that a start named by parameter gives the intercept), so that all curves share the fixed value.
#' @param correlation A correlation structure or NULL. The autocorrelation of the residuals within
#'   groups over time, \code{\link{corAR1}}, \code{\link{corCAR1}}, \code{\link{corExp}},
#'   \code{\link{corGaus}} or \code{\link{corARMA}} (or the same structures of
#'   the package nlme), e.g. \code{corCAR1(form=~ time | ID)}, for the gaussian and lognormal (on the
#'   log scale) families. NULL (default) for independent residuals. See \code{\link{corStruct}}; with
#'   a correlation structure, the weights are precision weights, with residual variance sigma^2/w.
#'   \code{corARMA} with several orders p or q fits the model for each combination and returns their
#'   comparison, a \code{gcTMBmodels} object (see \code{\link{fitmodels}} and \code{\link{corStruct}}).
#' @param variance A variance function or NULL. Heteroscedastic residuals with the standard deviation
#'   sigma g, \code{\link{varIdent}}, \code{\link{varPower}}, \code{\link{varConstPower}},
#'   \code{\link{varExp}}, the polynomial \code{\link{varPoly}} or the product \code{\link{varComb}} of
#'   these (or the same functions of the package nlme), e.g. \code{varIdent(form=~ 1 | Treatment)} for a variance
#'   for each treatment, or \code{varConstPower(form=~ rate(.))} for a standard deviation that grows
#'   with the growth rate of the curve, for the gaussian and lognormal (on the log scale) families.
#'   NULL (default) for a constant variance. See \code{\link{varFunc}}.
#' @param lower Numeric, a single value or a vector. Lower bounds for the model coefficients b1-b5, a single value or a vector with the same length as start. Bounds of fixed coefficients are ignored; variance parameters are unbounded.
#' @param upper Numeric, a single value or a vector. Upper bounds for the model coefficients b1-b5, a single value or a vector with the same length as start.
#' @param family Character string. The distribution of the response, one of "gaussian", "lognormal", "binomial", "betabinomial", "beta", "poisson", "nbinom2", and "nbinom1". For the lognormal family, log(y) is normal with mean log f(t) and standard deviation sigma: the curve f is the median of a positive response, with a constant coefficient of variation; the mean is f(t) exp(sigma^2/2). The negative binomial families are for overdispersed counts, with variance mu (1 + mu/theta) for nbinom2 and mu (1 + phi) for nbinom1, and the beta-binomial family for overdispersed binomial counts, with variance n mu (1 - mu) (1 + (n - 1)/(phi + 1)) for n trials, as in glmmTMB.
#' @param model Character string. The growth model: "logistic" (default), "gompertz", "hill", "weibull", "normal" or "gamma", each with an asymmetry parameter b5, "beta" or "beta_capped" for determinate growth, "chapmanrichards" or "korf" for height-diameter models in forestry, "preecebaines" for human growth in height, or "linear" for a straight line, see Details.
#' @param truncated Logical. If TRUE (default), the curve is truncated at a threshold time b4, by default fixed at 0: the response is zero up to b4 and then grows, see Details. FALSE for the curves without truncation. The beta, beta_capped, chapmanrichards, korf and preecebaines curves are never truncated.
#' @param link Named character vector or NULL. Links of the parameters b1-b5: NULL for the defaults, or links named by parameter, e.g. \code{link=c(b1="log", b3="inverse")}. The default is the identity link for all parameters, except the shape b3 of the weibull, gamma and korf models, which must be larger than 1 and has the link "logm1", log(b3 - 1), by default (\code{link=c(b3="identity")} gives the shape itself), and the coefficient b2 of korf, which must be positive and has the log link by default, as it grows with t^(b3 - 1) to values the optimiser cannot handle on its own scale (\code{link=c(b2="identity")} gives b2 itself). The links available for each parameter depend on its role in the model:
#'   \itemize{
#'     \item the asymptote b1: "identity", "log" or "logit" (for proportions); the slope b1 of the linear model: "identity" or "log";
#'     \item the time b2 (inflection point, half the asymptote, middle of puberty), the rate b2 of chapmanrichards: "identity" or "log"; the coefficient b2 of korf: "log" or "identity"; the intercept b2 of the linear model: "identity";
#'     \item a scale b3 (logistic, gompertz, normal): "identity", "inverse", with which its coefficients are the growth rate 1/b3, or "log"; the shape b3 of weibull, gamma and korf: "logm1", "identity" or "log"; any other b3 (the slope of hill, the shape of chapmanrichards, the end of growth of beta, the height of preecebaines): "identity" or "log";
#'     \item b4 (the threshold or start of growth, the intercept of chapmanrichards and korf, the rate of preecebaines) and the asymmetry b5: "identity" or "log".
#'   }
#'   A link that a model does not allow gives an error naming the allowed ones. The coefficients, and start, fix, lower, upper and curves of \code{\link{timeto}}, are on the scale of the links, see Details.
#' @param b1type Character string. The meaning of b1: "asymptote" (default), or "rate" for the maximum growth rate of the curve, see Details. With "rate", covariates and random effects on b1 are effects on the maximum growth rate, which \code{\link{anova.gcTMB}} and \code{\link{partest}} can test.
#' @param weights Numeric vector or NULL. Weights, one for each row of data; NULL (default) for a weight of 1 for every row. Unlike the
#'   \code{weights} of nlme, which are variance functions (\code{varFunc}), these are numeric case
#'   weights of the log-likelihood; with a correlation structure, they are precision weights, as
#'   \code{weights=varFixed(~ 1/w)} in nlme.
#' @param gsl Numeric vector, list or NULL. Lower bounds of a grid search for the starting values, in the form of start: the coefficients, or a list with \code{fixef}, \code{VarCorr} (the variances of the random effects) and \code{sigma}, e.g. \code{gsl=list(VarCorr=1, sigma=0.5)}; NA for no bound. If gsl, gsu and gsn are all NULL (default), no grid search is performed and the starting values come from linear models (method "lm" of gcTMBstart); if any of them is given, the grid search runs, with NULL for the others meaning no bounds (the default ranges of b2 and b3) and 10 grid points. A parameter is searched only with a range: both bounds, or the default ranges of b2 and b3. A grid with variances of the random effects or sigma is evaluated on the likelihood of the model with its random effects (much slower), otherwise without random effects. The grid search evaluates the likelihood at every point of the grid, without optimising, and the fit is a single optimisation from the best point. See \code{\link{gcTMBstart}} for how gsl, gsu and gsn combine.
#' @param gsu Numeric vector, list or NULL. Upper bounds of a grid search, in the same form as gsl, e.g. \code{gsu=list(VarCorr=100, sigma=10)}; see gsl for NULL.
#' @param gsn Integer or NULL. Number of grid points: a single number for all the searched parameters, a vector for the coefficients in the form of start, or a list with \code{fixef}, \code{VarCorr} and \code{sigma}, e.g. \code{gsn=list(fixef=1, VarCorr=5, sigma=5)}; NA for 10 points, and 1 for a parameter that is not searched. \code{gsn=10} alone runs a grid search over the default ranges of b2 and b3; see gsl for NULL.
#' @param control List. Control parameters, the arguments of \code{\link{gcTMBcontrol}}, e.g. \code{list(iter.max=2000)}. See \code{\link{gcTMBcontrol}} for details. A misspelled name, e.g. \code{restrat}, is read as the closest argument, with a message.
#' @param ... Only for misspelled argument names: a name within one or two letters of exactly one
#'   argument is read as that argument, with a message, e.g. \code{modle} as \code{model}, and the
#'   British or American spelling of an argument (e.g. \code{optimizer} for \code{optimiser} in \code{control}) without one;
#'   any other argument is an error, as for a function without \code{...}. The methods of gcTMB
#'   read misspelled arguments in the same way.
#' @param verbose Logical or integer. Progress messages to follow a long fit: FALSE (default) for none;
#'   TRUE for a line at each stage of the fit (starting values, building the TMB objective, fitting,
#'   the refinement at the threshold b4, the restart of \code{control=list(restart=TRUE)} and the
#'   covariance of the estimates, sdreport) with the time it took, and, during the optimisation, the
#'   negative log-likelihood, the largest absolute gradient and the elapsed time every 10 iterations;
#'   a whole number n for these lines every n iterations. The iterations are counted by the gradient
#'   evaluations of nlminb, one per iteration. At the first iteration a line says whether the
#'   optimisation \emph{started} from a finite likelihood and gradient. A grid search of the
#'   starting values (gsl, gsu, gsn) says that it checks the likelihood at the grid points, and every
#'   10 (or n) points the lowest negative log-likelihood so far; the fit starts from the best point,
#'   kept in \code{fit$startvalues}. In the console of RStudio or
#'   Positron and in terminals the messages are coloured: green for a good start, a converged
#'   optimiser and a largest absolute gradient below 1e-3 (the gradtol of \code{\link{converged}}), red
#'   for a likelihood that is not finite and an optimiser that did not converge, and the times green
#'   below 10 s, yellow below a minute and magenta above: the time of a stage by its duration, and the
#'   elapsed time of a progress line by the time since the previous line (e.g. the last 10
#'   iterations), so that a colour other than green shows at a glance that the optimiser or the grid
#'   search slows down. \code{options(gcTMB.colour = FALSE)} turns the
#'   colours off, here and in the coefficient table of the printed summary (as does the environment variable NO_COLOR), \code{TRUE} on. The messages can be suppressed by
#'   \code{\link{suppressMessages}}, and \code{\link{refit}} reuses the argument as any other.
#'
#' @details The logistic, gompertz, hill, weibull, normal and gamma curves are sigmoid growth curves,
#' often used in agronomy and ecology; they increase from 0 towards the asymptote b1:
#' \itemize{
#'   \item logistic: f(t) = b1 / (1 + exp(-(t - b2)/b3)), symmetric around b2, where the curve
#'     reaches half of its asymptote;
#'   \item gompertz: f(t) = b1 exp(-exp(-(t - b2)/b3)); it reaches exp(-1), about 37\%, of its
#'     asymptote at b2 and approaches the asymptote more slowly than it leaves zero;
#'   \item hill: f(t) = b1 / (1 + (b2/t)^b3), a logistic curve in log t (log-logistic),
#'     b1 / (1 + exp(-b3 (log t - log b2))); b2 is the time at which the curve reaches half of its
#'     asymptote, and b3 the slope on the log time axis;
#'   \item weibull: f(t) = b1 (1 - exp(-(b3 - 1)/b3 (t/b2)^b3)); b2 is the inflection point and b3 > 1
#'     the shape;
#'   \item normal: f(t) = b1 Phi((t - b2)/b3), with the standard normal distribution function Phi;
#'     symmetric around b2, where the curve reaches half of its asymptote;
#'   \item gamma: f(t) = b1 F(t), with F the cumulative distribution function (CDF) of the gamma
#'     distribution with shape b3 > 1 and scale b2/(b3 - 1), whose density has its mode at b2: b2 is the inflection
#'     point and b3 the shape;
#'   \item linear: f(t) = b1 t + b2, a straight line with slope b1 and intercept b2, for comparison
#'     with the growth curves. It has no asymptote, does not use b3-b5 and is not truncated;
#'     \code{\link{timeto}} gives the times at which it reaches given responses
#'     (\code{type="absolute"}), and \code{\link{maxrate}} its constant rate b1.
#' }
#' Five more curves are never truncated: the beta curves of determinate growth, the height-diameter
#' models chapmanrichards and korf, common in forestry, and the preecebaines model of human growth:
#' \itemize{
#'   \item chapmanrichards: f(t) = b4 + b1 (1 - exp(-b2 t))^b3, the Chapman-Richards curve of
#'     Richards (1959) in its usual form for height-diameter models,
#'     zero above the intercept b4 up to t = 0: b1 is the asymptote, b2 the rate, b3 the shape and b4
#'     the intercept, fixed by default at the breast height of 1.3 m (\code{start=c(b4=0)} for a curve
#'     from zero, \code{fix=c(b4=FALSE)} to estimate it).
#'     For b3 > 1 the inflection point is at log(b3)/b2, where the curve reaches (1 - 1/b3)^b3 of its
#'     asymptote; for b3 <= 1 it grows fastest at t = 0;
#'   \item beta: the beta growth function of Yin et al. (2003), eqn 8 (with b4 = 0 there),
#'     f(t) = b1 (1 + (b3 - t)/(b3 - b2)) ((t - b4)/(b3 - b4))^((b3 - b4)/(b3 - b2)) for
#'     b4 < t < 2 b3 - b2, and zero otherwise: b1 is the maximum w_max, b2 the time t_m of the maximum
#'     growth rate, b3 the end of growth t_e, where the curve reaches b1, and b4 the start of growth
#'     t_b, b4 < b2 < b3. After b3 the curve falls back to zero at 2 b3 - b2, for responses that
#'     decline after their maximum, e.g. biomass lost after maturity;
#'   \item beta_capped: the same curve up to b3, and b1 from b3 on, the beta sigmoid growth function
#'     of Yin et al. for determinate growth that stops at its maximum;
#'   \item korf: f(t) = b4 + b1 exp(b2/((1 - b3) t^(b3 - 1))) for t > 0, and b4 up to t = 0, the Korf
#'     curve: b1 is the asymptote above the intercept b4, b2 > 0 a coefficient, b3 > 1 the shape, and
#'     b4 the intercept as for chapmanrichards. The inflection point is at t = (b2/b3)^(1/(b3 - 1)),
#'     where the curve reaches exp(-b3/(b3 - 1)) of its asymptote;
#'   \item preecebaines: model 1 of Preece and Baines (1978) for human growth in height,
#'     f(t) = b1 - 2 (b1 - b3)/(exp(b4 (t - b2)) + exp(b5 (t - b2))): the adult height b1, the age b2 in
#'     the middle of puberty, the height b3 at b2, and the rates b4 < b5 of growth before and during
#'     puberty, which are estimated by default. \code{\link{maxrate}} gives the peak of the pubertal
#'     growth spurt (the peak height velocity); \code{b1type="rate"} is not available.
#' }
#' \strong{Relation to nlme.} Parts of the interface follow the package nlme (Pinheiro and Bates,
#' 2000), so that models can be moved between \code{nlme::nlme}/\code{nlme::gnls} and gcTMB:
#' \itemize{
#'   \item the fixed and random effects are formulas for the parameters, as the arguments \code{fixed}
#'     and \code{random} of \code{nlme::nlme}: \code{fform=b1 + b2 ~ trt} or
#'     \code{fform=list(b1 ~ trt, b2 ~ 1)}, and \code{rform=b1 + b2 ~ 1 | ID}. The random effects of a
#'     formula have an unstructured covariance matrix, as \code{pdSymm}; uncorrelated random effects,
#'     as \code{pdDiag}, are separate terms, e.g. \code{rform=list(b1 ~ 1 | ID, b2 ~ 1 | ID)} or
#'     \code{b1 ~ x || ID}. Nested factors (\code{1 | site/ID}) and the double bar use the syntax
#'     of lme4;
#'   \item the correlation structures \code{\link{corAR1}}, \code{\link{corCAR1}}, \code{\link{corExp}}
#'     and \code{\link{corGaus}} have the
#'     arguments and the parameterisation of nlme, whose objects are accepted as well, and
#'     \code{residuals(fit, type="normalized")} gives the normalized residuals of nlme;
#'   \item the variance functions \code{\link{varIdent}}, \code{\link{varPower}},
#'     \code{\link{varConstPower}}, \code{\link{varExp}} and \code{\link{varComb}} go in the argument
#'     \code{variance} (the argument \code{weights} of nlme), with the arguments and parameterisation of
#'     nlme, plus the growth rate \code{rate(.)} as a covariate and the polynomial \code{\link{varPoly}};
#'   \item \code{\link{fixef}}, \code{\link{ranef}} and \code{\link{VarCorr}} are generics with the names
#'     of those of nlme, and work for gcTMB, nlme and lme4 fits whichever package is attached last;
#'   \item \code{predict} and \code{fitted} with \code{random=FALSE} correspond to \code{level=0} of
#'     nlme (the population curves), and with \code{random=TRUE} to the innermost level.
#' }
#' The differences: gcTMB fits by maximum likelihood (the Laplace approximation with random
#' effects), so its log-likelihoods, AIC and likelihood ratio tests compare with nlme fits with
#' \code{method="ML"}, not with the default REML of \code{nlme::lme} and \code{nlme::gls}; the
#' integration over the random effects is exact for gaussian responses with random effects that enter
#' the curve linearly, e.g. random asymptotes, where nlme's linearisation can stop slightly short of
#' the maximum. \code{coef}
#' returns the estimated coefficients and variance parameters, not the coefficients of each group as
#' \code{coef} of nlme (use \code{predict(fit, type="parameters")} for those); \code{weights} are
#' numeric weights, not variance functions; and the results of \code{ranef} and \code{VarCorr} have
#' the format of lme4 (a list of data frames, and of covariance matrices). \code{\link{confint.gcTMB}}
#' gives the intervals of \code{intervals} of nlme.
#'
#' The asymmetry b5, the truncation at the threshold b4, the maximum growth rates and inflection
#' points, the rate 1/b3 and the small-sample inference are described in the vignette,
#' \code{vignette("gcTMB")}; the links in the argument \code{link}.
#'
#' With \code{b1type="rate"}, b1 is the maximum growth rate of the curve, the slope at its inflection
#' point (see \code{\link{maxrate}}), instead of the asymptote; the asymptote is b1 divided by the
#' maximum growth rate of the curve with asymptote 1, which depends on b2-b5. The model is the same as
#' with the asymptote, unless b1 has random effects, which are then random maximum growth rates.
#' \code{predict(type="parameters")} gives the asymptote as well. The maximum growth rate has a closed
#' form for all the models with b5 = 1, and for the logistic (Richards) and hill curves also with an
#' asymmetry b5; the gompertz, weibull, normal and gamma models need b5 fixed at 1. The hill curve has
#' a maximum growth rate at a positive time only for b3 b5 > 1. For the linear model, b1 is the rate
#' anyway.
#'
#' @return A gcTMB object, with methods for \code{print}, \code{summary}, \code{coef}, \code{vcov},
#'   \code{predict}, \code{confint}, \code{anova}, \code{plot} and others, see \code{\link{gcTMB-methods}}.
#'   The time the fit took is kept in \code{fit$runtime}, in seconds: \code{total}, and \code{fitting}
#'   for the optimisation alone (without the starting values, the building of the TMB objective and
#'   the covariance of the estimates); the bootstrap and other refits use it to offer parallel fits
#'   and to colour their progress bar (see \link{gcTMB_parallel}).
#'   The starting values of the fit are kept in \code{fit$startvalues}, a start list: the
#'   coefficients (\code{fixef}), the covariance matrices of the random effects (\code{VarCorr}) and
#'   \code{sigma} (the residual standard deviation, or the dispersion parameter of the family; absent
#'   for poisson and binomial), whether they come from \code{start}, the grid search or the data, and,
#'   as a record, the parameters of the correlation structure (\code{correlation}) and of the variance
#'   function (\code{variance}) on their natural scales, as \code{\link{corpars}} and
#'   \code{\link{varpars}}. It can be given as \code{start} to another fit, which ignores
#'   \code{correlation} and \code{variance}.
#' @references Pinheiro, J.C. and Bates, D.M. (2000). Mixed-Effects Models in S and S-PLUS.
#'   Springer, New York.
#'
#'   Preece, M.A. and Baines, M.J. (1978). A new family of mathematical models describing the human
#'   growth curve. Annals of Human Biology 5, 1-24.
#'
#'   Richards, F.J. (1959). A flexible growth function for empirical use. Journal of Experimental
#'   Botany 10, 290-300.
#'
#'   Yin, X., Goudriaan, J., Lantinga, E.A., Vos, J. and Spiertz, H.J. (2003). A flexible sigmoid
#'   function of determinate growth. Annals of Botany 91, 361-371.
#' @seealso \code{\link{maxrate}} for the maximum growth rate and its timing,
#'   \code{\link{timeto}} for the times to reach a level of the asymptote,
#'   \code{\link{gcTMBstart}} for the starting values.
#' @examples
#' # logistic growth of the faba bean plants
#' fit <- gcTMB(Height ~ DAS, data=FabaHeights25, model="logistic")
#' summary(fit)
#'
#' # the other models, compared by AIC
#' fitg <- gcTMB(Height ~ DAS, data=FabaHeights25, model="gompertz")
#' fith <- gcTMB(Height ~ DAS, data=FabaHeights25, model="hill")
#' fitw <- gcTMB(Height ~ DAS, data=FabaHeights25, model="weibull")
#' fitn <- gcTMB(Height ~ DAS, data=FabaHeights25, model="normal")
#' fitgam <- gcTMB(Height ~ DAS, data=FabaHeights25, model="gamma")
#' fitlin <- gcTMB(Height ~ DAS, data=FabaHeights25, model="linear")
#' # the forestry models from zero instead of their default intercept, the breast height of 1.3 m
#' fitcr <- gcTMB(Height ~ DAS, data=FabaHeights25, model="chapmanrichards", start=c(b4=0))
#' fitb <- gcTMB(Height ~ DAS, data=FabaHeights25, model="beta_capped")
#' fitk <- gcTMB(Height ~ DAS, data=FabaHeights25, model="korf", start=c(b4=0))
#' AIC(fit, fitg, fith, fitw, fitn, fitgam, fitlin, fitcr, fitb, fitk)
#'
#' # a height-diameter model from the breast height of 1.3 m, the default intercept b4
#' gcTMB(Height ~ DBH, data=PineHeightDiameter, model="chapmanrichards")
#'
#' # the Richards curve: the logistic model with an estimated asymmetry b5
#' fitr5 <- gcTMB(Height ~ DAS, data=FabaHeights25, fix=c(b5=FALSE))
#' coef(fitr5)
#'
#' # the rate 1/b3 instead of the scale b3
#' gcTMB(Height ~ DAS, data=FabaHeights25, link=c(b3="inverse"))
#'
#' # treatment effects on the asymptote as ratios, with the log link
#' FabaHeights25$trt <- factor(FabaHeights25$Treatment)
#' fitl <- gcTMB(Height ~ DAS, fform=b1 ~ trt, data=FabaHeights25, link=c(b1="log"))
#' exp(coef(fitl)[2:5])
#'
#' # treatment effects on the asymptote and random effects of the plants
#' FabaHeights25$trt <- factor(FabaHeights25$Treatment)
#' fitre <- gcTMB(Height ~ DAS, fform=b1 ~ trt, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25)
#' summary(fitre)
#'
#' # treatment effects on the maximum growth rate, b1 with b1type = "rate", tested by a likelihood
#' # ratio test and compared with the first treatment
#' fitr <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25, b1type="rate")
#' fitr0 <- gcTMB(Height ~ DAS, fform=b2 ~ trt, data=FabaHeights25, b1type="rate")
#' anova(fitr0, fitr)
#' partest(fitr, newdata=data.frame(trt=levels(FabaHeights25$trt)))
#'
#' # residuals of each plant correlated over time, continuous-time AR(1)
#' fitc <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25,
#'               correlation=corCAR1(form=~ DAS | Plant_ID))
#' corpars(fitc)
#'
#' # progress of the fit: its stages, and every 5 iterations of the optimiser
#' fitv <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25, verbose=5)
#'
#' # pod counts with a poisson distribution
#' gcTMB(Pods ~ DAS, data=FabaCounts23, family="poisson")
#'
#' # no pods before a threshold b4, after which the count grows
#' fitt <- gcTMB(Pods ~ DAS, data=FabaCounts23, family="poisson", fix=c(b4=FALSE))
#' coef(fitt)
#' @export

gcTMB <- function(form, fform=NULL, rform=NULL, data, start=NULL, fix=NULL, correlation=NULL, variance=NULL, lower=-Inf, upper=Inf, family="gaussian", model="logistic", truncated=TRUE, link=NULL, b1type=c("asymptote", "rate"), weights=NULL, gsl=NULL, gsu=NULL, gsn=NULL, control=list(), verbose=FALSE, ...){
  # misspelled argument names are read as the closest argument (see fixtypos); others are an error
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "gcTMB"))) return(eval.parent(cl))
  unusedargs(match.call())
  # corARMA with several orders: a fit for each combination, compared by fitmodels()
  if (armagrid(correlation)) return(eval.parent(armagridcall(match.call(), correlation, model, data, rform)))
  # the runtime of the fit, kept in fit$runtime
  tstart <- proc.time()[["elapsed"]]
  prog <- fitprogress(verbose)
  b1type <- match.arg(b1type)
  # control list
  if (is.list(control)) names(control) <- fixnames(names(control), names(formals(gcTMBcontrol)), "gcTMB", "control")
  control <- do.call(gcTMBcontrol, control)
  dd <- gcTMBdata(form, fform=fform, rform=rform, data=data, weights=weights, family=family, model=model, truncated=truncated, link=link, b1type=b1type,
                  correlation=correlation, variance=variance)
  # fix says which coefficients are fixed, not at which values (a list or numbers gave a fit whose
  # predictions did not use the fixed values)
  if (!is.null(fix) && (!is.atomic(fix) || !is.logical(fix) || anyNA(fix))){
    stop("fix must be a logical vector, e.g. fix=c(b5=TRUE), with the values of the fixed parameters in start, ",
         "e.g. start=c(b5=1.5); not ", deparse1(substitute(fix), width.cutoff=60L), ".", call.=FALSE)
  }
  fixnamed <- !is.null(names(fix))
  fix0 <- fix
  # a start list: the coefficients (fixef), and the variances of the random effects and sigma
  startvar <- splitstart(start, dd, rform)
  start <- defaultstart(parvector(startvar$fixef, dd$npi, NA, "start"), dd)
  fix <- defaultfix(fix, dd$npi, dd$mod)
  if (fixnamed && any(fix & is.na(start) & dd$npi < 4)){
    stop("give the values of the fixed parameters in start, e.g. start=c(b1=10), fix=c(b1=TRUE).")
  }
  fix[dd$npi %in% unusedpars(dd$mod, dd$trunc)] <- TRUE
  start <- fixedcovariates(dd, start, fix, fixbyname=is.null(fix0) || fixnamed)
  checkb1rate(dd, start, fix)

  # starting values for parameters with NA in start
  method <- if (is.null(gsl) & is.null(gsu) & is.null(gsn)) "lm" else "grid"
  # the grid search reports its points itself
  if (!is.null(prog) && method == "lm") prog$step("starting values (linear models)")
  sv <- gcTMBstartvals(dd, start, fix, method=method, gsl=gsl, gsu=gsu, gsn=gsn, rform=rform, startvar=startvar, prog=prog)
  start <- sv$fixef
  startvar <- sv$startvar
  if (!is.null(prog)){
    if (method == "lm") prog$stepdone()
    prog$step("building the TMB objective")
  }
  obj <- gcTMBobj(dd, start, fix, rform=rform, startvar=startvar)
  if (!is.null(prog)) prog$stepdone()
  # random effects: if the Laplace approximation fails at the starting values, e.g. starting values
  # far from the population curve, start from the fit without random effects
  if (!is.null(rform) && !is.finite(suppressWarnings(obj$fn(obj$par)))){
    if (!is.null(prog)) prog$step("the likelihood is not finite at the starting values; starting values from the fit without random effects", warn=TRUE)
    fit0 <- tryCatch(suppressWarnings(gcTMB(form, fform=fform, rform=NULL, data=data, start=start, fix=fix, weights=weights,
                                            lower=lower, upper=upper, family=family, model=model, truncated=truncated,
                                            link=link, b1type=b1type, control=control)),
                     error=function(e) NULL)
    if (!is.null(fit0) && is.finite(fit0$opt$objective)){
      start[!fix] <- fit0$estimates[seq_len(sum(!fix))]
      obj <- gcTMBobj(dd, start, fix, rform=rform, startvar=startvar)
    }
    if (!is.null(prog)) prog$stepdone()
  }
  # a variance function of 0 at some observations: a warning, and the optimiser is left to try
  zerovar <- !is.null(variance) && zerovarwarn(obj, obj$par, variance)
  # the object the optimiser uses: with verbose, a copy that reports the iterations
  tobj <- if (is.null(prog)) obj else prog$wrap(obj)

  # bounds apply to the free coefficients only, not to the variance parameters
  bounds <- function(b, inf){
    if (length(b) == 1) b <- rep(b, length(start))
    if (length(b) != length(start)) stop("lower and upper must be a single value or have the same length as start.")
    c(b[!fix], rep(inf, length(obj$par) - sum(!fix)))
  }
  lower <- bounds(lower, -Inf)
  upper <- bounds(upper, Inf)

  ctrl <- list(iter.max=control$iter.max, eval.max=control$eval.max)
  # control onerror="warning": an error of the fitting is kept in fiterror, and the fit continues
  # from the fallback, e.g. the starting values
  fiterror <- NULL
  catchfit <- function(expr, fallback){
    if (control$onerror == "stop") return(expr)
    tryCatch(expr, error=function(e){
      fiterror <<- c(fiterror, conditionMessage(e))
      fallback()
    })
  }
  failedopt <- function(par) function(){
    objective <- tryCatch(as.numeric(obj$fn(par)), error=function(e) NaN)
    list(par=par, objective=objective, convergence=1L, message=paste("error:", fiterror[length(fiterror)]),
         iterations=0L, evaluations=c("function"=0L, gradient=0L))
  }
  # with control restart=TRUE, the warnings of the optimiser (e.g. "NA/NaN function evaluation") name
  # the round of fitting they come from: the first fit or the restart
  # (kept in rwarn, to report the warnings of the first round that the restart did not give again)
  rwarn <- list(first=character(), second=character())
  roundwarnings <- function(expr, round){
    if (!isTRUE(control$restart)) return(expr)
    withCallingHandlers(expr, warning=function(w){
      rwarn[[round]] <<- c(rwarn[[round]], conditionMessage(w))
      warning(round, " round of fitting: ", conditionMessage(w), call.=FALSE)
      invokeRestart("muffleWarning")
    })
  }
  tfit <- proc.time()[["elapsed"]]
  if (!is.null(prog)) prog$round(if (isTRUE(control$restart)) "first round of fitting" else "fitting")
  opt <- roundwarnings(catchfit({
    if (is.null(rform)){
      # Newton steps with the Hessian; quasi-Newton steps if the Hessian is not finite on the way, e.g.
      # for parameters far outside the range of the data
      tryCatch(nlminb(start=obj$par, objective=tobj$fn, gradient=tobj$gr, hessian=obj$he, lower=lower, upper=upper, control=ctrl),
               error=function(e) nlminb(start=obj$par, objective=tobj$fn, gradient=tobj$gr, lower=lower, upper=upper, control=ctrl))
    } else {
      opt <- nlminb(start=obj$par, objective=tobj$fn, gradient=tobj$gr, lower=lower, upper=upper, control=ctrl)
      retryvariances(tobj, opt, dd$re$terms, lower, upper, ctrl)
    }
  }, failedopt(obj$par)), "first")
  # truncated curves: the likelihood has a kink in the threshold b4 at each observation time, where
  # the optimiser often stops before the other parameters are optimal
  i4 <- which(dd$npi[!fix] == 4)
  restartnext <- if (isTRUE(control$restart)) "the second round optimises once more from these estimates (restart)."
  if (!is.null(prog)) prog$rounddone(opt, then=if (isTRUE(dd$trunc) && length(i4) > 0) "the fit is refined at the threshold b4." else restartnext)
  if (isTRUE(dd$trunc) && length(i4) > 0 && is.finite(opt$objective) && opt$convergence != 0){
    if (!is.null(prog)) prog$round("refining the fit at the threshold b4")
    opt0 <- opt
    opt <- roundwarnings(catchfit(thresholdopt(tobj, opt, i4, lower, upper, ctrl, dd, start, fix), function() opt0), "first")
    if (!is.null(prog)) prog$rounddone(opt, then=restartnext)
  }
  # restart: once more from the estimates, if the optimiser did not report convergence or the gradient
  # is large; the better of the two optima is kept, and the improvement shows whether the first one
  # was already at the maximum (see converged)
  restart <- NULL
  if (isTRUE(control$restart) && is.finite(opt$objective)){
    gr0 <- tryCatch(max(abs(obj$gr(opt$par))), error=function(e) Inf)
    if (opt$convergence != 0 || !is.finite(gr0) || gr0 > 1e-3){
      if (!is.null(prog)) prog$round("second round of fitting (restart from the estimates)")
      opt2 <- roundwarnings(tryCatch(nlminb(start=opt$par, objective=tobj$fn, gradient=tobj$gr, lower=lower, upper=upper, control=ctrl),
                                     error=function(e) NULL), "second")
      improvement <- if (!is.null(opt2) && is.finite(opt2$objective)) opt$objective - opt2$objective else NA_real_
      restart <- list(improvement=improvement, convergence=opt$convergence, message=opt$message, maxgrad=gr0)
      if (!is.null(prog) && !is.null(opt2)) prog$rounddone(opt2)
      # the warnings of the first round that the restart did not give again
      gone <- setdiff(unique(rwarn$first), rwarn$second)
      if (length(gone) > 0 && !is.null(opt2)){
        warning("second round of fitting: the restart did not give the warning", if (length(gone) > 1) "s", " of the first round: ",
                paste0("\"", gone, "\"", collapse=", "), call.=FALSE)
      }
      if (!is.na(improvement) && improvement >= 0) opt <- opt2
      obj$fn(opt$par)
      if (!is.null(prog)){
        # a restart that barely changed the log-likelihood, with a moderate gradient at the kept
        # optimum, shows that the maximum was found: the same rule as converged() with its defaults
        gr1 <- tryCatch(max(abs(obj$gr(opt$par))), error=function(e) Inf)
        stable <- is.finite(improvement) && abs(improvement) < formals(converged)$lltol &&
          is.finite(gr1) && gr1 <= formals(converged)$restartgradtol
        if (stable) prog$note(sprintf("the restart barely changed the log-likelihood (by %.3g): the optimum seems to have been found",
                                      improvement), good=TRUE)
        else prog$note(sprintf("the restart improved the log-likelihood by %.3g", improvement))
      }
    } else if (!is.null(prog)){
      prog$note("no restart needed")
    }
  }
  tfit <- proc.time()[["elapsed"]] - tfit
  if (!is.null(variance) && !zerovar) zerovarwarn(obj, opt$par, variance, "estimates")
  if (!is.null(fiterror)){
    warning("the fit failed: ", fiterror[1], if (is.null(opt$iterations) || opt$iterations == 0)
      "; the object is returned at the starting values" else "; the object is returned at the last optimum", call.=FALSE)
  } else if (!is.finite(opt$objective)){
    warning("the negative log-likelihood is not finite at the estimates; some observations may be impossible under the model. Fix: ", fithint("nonfinite"), call.=FALSE)
  } else if (opt$convergence != 0){
    warning("the optimiser did not converge: ", optexplain(opt$message), call.=FALSE)
  }
  res <- list()
  res$call <- match.call()
  res$data <- dd$data
  res$formula <- form
  res$family <- family
  res$model <- model
  res$truncated <- dd$trunc
  res$b1type <- b1type
  res$link <- dd$link
  res$start <- start
  res$startvalues <- startlist(obj, dd, start, rform, coefnames(dd$Xs))
  res$fix <- fix
  res$Xs <- dd$Xs
  res$fform <- dd$fform
  res$fterms <- dd$fterms
  res$coefnames <- coefnames(dd$Xs)
  res$rform <- rform
  res$reterms <- dd$re$terms
  res$correlation <- correlation
  res$variance <- variance
  res$varlevels <- dd$var$levels
  # the grouping factor of the random effects that groups the residuals, for a form without a group
  if (!is.null(correlation) && is.null(corform(correlation)$group) && length(dd$re$terms) > 0){
    res$corgroup <- dd$re$terms[[which.max(vapply(dd$re$terms, function(tm) length(tm$levels), integer(1)))]]$group
  }
  res$estimates <- opt$par
  res$lower <- lower
  res$upper <- upper
  res$opt <- opt
  res$restart <- restart
  res$control <- control
  res$obj <- obj
  # without random effects, the Hessian by automatic differentiation: the default finite differences of
  # sdreport use absolute steps, which fail for coefficients on a small scale
  # a failed optimisation has no covariance of the estimates; a failed sdreport gives the estimates
  # without standard errors
  dosdr <- !isFALSE(control$sdreport) && is.null(fiterror)
  if (dosdr && !is.null(prog)) prog$step("covariance of the estimates (sdreport)")
  res$sdrl <- if (!dosdr) nosdreport(obj, opt, dd$re$terms) else
    catchfit(sdreport(obj, par.fixed=opt$par, hessian.fixed=if (is.null(rform)) obj$he(opt$par)),
             function(){
               warning("the fit failed: ", fiterror[length(fiterror)], "; the object is returned without standard errors", call.=FALSE)
               nosdreport(obj, opt, dd$re$terms)
             })
  if (dosdr && !is.null(prog)) prog$stepdone()
  res$fiterror <- fiterror
  # NaN standard errors of a Hessian that is not positive definite are reported by summary.gcTMB
  res$ssdrl <- if (inherits(res$sdrl, "nosdreport")) nosdrsummary(res$sdrl) else suppressWarnings(summary(res$sdrl))
  # residual degrees of freedom for small-sample inference of gaussian and lognormal models without
  # random effects (lognormal: gaussian for log(y)): observations with positive weights minus free coefficients
  if (isTRUE(control$smallsample) && family %in% c("gaussian", "lognormal") && length(dd$re$terms) == 0 && is.null(correlation) && is.null(variance)){
    rdf <- sum(dd$w > 0) - sum(!fix)
    if (rdf > 0) res$rdf <- rdf else warning("no residual degrees of freedom; the standard errors use the maximum likelihood estimate of the residual variance.", call.=FALSE)
  }
  # seconds: in all, and of the optimisation alone (without the starting values, the building of the
  # TMB objective and sdreport); refits from the estimates, e.g. of the bootstrap, take about the latter
  res$runtime <- c(total=proc.time()[["elapsed"]] - tstart, fitting=tfit)
  class(res) <- "gcTMB"
  if (!is.null(prog)) prog$total()
  return(res)
}


# progress messages of a fit with verbose (NULL without): a line at each stage of the fit, and during
# the optimisation, every `every` iterations of nlminb (counted by its gradient evaluations, one per
# iteration), the negative log-likelihood, the largest absolute gradient and the elapsed time. wrap gives
# a copy of the TMB object whose fn and gr are counted; the fit keeps the original.
# clock: the elapsed time in seconds (replaced in the tests)
fitprogress <- function(verbose, clock=function() proc.time()[["elapsed"]]){
  ok <- length(verbose) == 1 && !is.na(verbose) &&
    (is.logical(verbose) || (is.numeric(verbose) && verbose >= 0 && verbose == round(verbose)))
  if (!ok) stop("verbose must be TRUE, FALSE or a whole number of iterations between the progress lines, e.g. verbose=5.", call.=FALSE)
  every <- if (is.logical(verbose)) 10*verbose else verbose
  if (every == 0) return(NULL)
  now <- clock
  t0 <- now()
  tstage <- t0
  # the time of the last progress line of a round or grid search
  tline <- t0
  niter <- 0L
  lastx <- NULL
  lastf <- NA_real_
  gridbest <- Inf
  gridn <- 0L
  col <- progcolours(usecolour())
  # times: seconds below a minute, minutes and seconds above; coloured by the duration d, green below
  # 10 s, yellow below a minute, magenta above. The time of a stage is its duration; a progress line
  # gives the elapsed time, coloured by the time since the previous line (sincelast), so that the colour
  # shows whether the optimiser or the grid search slows down
  secs <- function(t, d=t){
    s <- if (t < 60) sprintf("%.1f s", t) else sprintf("%d min %02d s", as.integer(t %/% 60), as.integer(round(t %% 60)))
    (if (d < 10) col$green else if (d < 60) col$yellow else col$magenta)(s)
  }
  elapsed <- function(){
    tn <- now()
    d <- tn - tline
    tline <<- tn
    secs(tn - t0, d)
  }
  # 8 significant digits, with trailing zeros; red if not finite
  nll <- function(f) if (is.finite(f)) formatC(f, digits=8, format="fg", flag="#") else col$red(format(f))
  # the largest absolute gradient: green below the gradtol of converged(), 1e-3
  grad <- function(g) (if (is.finite(g) && g < 1e-3) col$green else identity)(sprintf("%.2e", g))
  head <- col$cyan("gcTMB:")
  list(
    # a stage without iterations: its name, then its time on the same line
    step=function(text, warn=FALSE){
      tstage <<- now()
      message(head, " ", if (warn) col$yellow(text) else text, " ... ", appendLF=FALSE)
    },
    stepdone=function() message(secs(now() - tstage)),
    note=function(text, good=FALSE) message(head, " ", if (good) col$green(text) else text),
    # a stage of optimisation: its name, the progress lines, and a summary of its optimum
    round=function(text){
      tstage <<- now()
      tline <<- tstage
      niter <<- 0L
      message(head, " ", col$bold(text))
    },
    # then: what follows the round by itself if it did not converge (a refinement or a restart), said
    # instead of the suggested fix. The optimiser's message is green if it converged, orange if it
    # stopped without convergence at a finite likelihood (e.g. false convergence (8), a warning: the fit
    # may well be at the maximum), and red if the likelihood is not finite or the fit failed
    rounddone=function(opt, then=NULL){
      ok <- identical(as.integer(opt$convergence), 0L) && is.finite(opt$objective)
      failed <- !is.finite(opt$objective) || startsWith(as.character(opt$message), "error:")
      message(sprintf("  %d iterations, -logLik %s, %s: %s", niter, nll(opt$objective), secs(now() - tstage),
                      (if (ok) col$green else if (failed) col$red else col$orange)(opt$message)))
      if (!ok) message("  ", if (!is.null(then) && is.finite(opt$objective)) paste(col$yellow("next:"), then)
                       else paste(col$yellow("fix:"), fithint(if (is.finite(opt$objective)) optcode(opt$message) else "nonfinite")))
    },
    wrap=function(obj){
      tobj <- obj
      tobj$fn <- function(x, ...){
        f <- obj$fn(x, ...)
        lastx <<- x
        lastf <<- as.numeric(f)
        f
      }
      tobj$gr <- function(x, ...){
        g <- obj$gr(x, ...)
        niter <<- niter + 1L
        # nlminb evaluates the function before the gradient at the same point
        f <- if (identical(x, lastx)) lastf else NA_real_
        # the first iteration: whether the optimisation started from a finite likelihood and gradient
        if (niter == 1L){
          if (is.finite(f) && all(is.finite(g))) message("  ", col$green("started"), ": -logLik ", nll(f), " at the starting values")
          else {
            message("  ", col$red("not finite"), " at the starting values: -logLik ", nll(f), ", max|grad| ", format(max(abs(g))))
            message("  ", col$yellow("fix:"), " ", fithint("nonfinite"))
          }
        }
        if (niter %% every == 0)
          message(sprintf("  iter %4d  -logLik %s  max|grad| %s  %s", niter, nll(f), grad(max(abs(g))), elapsed()))
        g
      }
      tobj
    },
    # the grid search of the starting values: the likelihood at each grid point, and every `every`
    # points the lowest negative log-likelihood so far
    gridstart=function(n, lap){
      tstage <<- now()
      tline <<- tstage
      gridn <<- n
      gridbest <<- Inf
      message(head, " ", col$bold("starting values (grid search)"), sprintf(": checking the likelihood at %d grid point%s%s",
              n, if (n > 1) "s" else "", if (lap) ", with the random effects" else ""))
    },
    gridpoint=function(k, f){
      if (is.finite(f) && f < gridbest) gridbest <<- f
      if (k %% every == 0) message(sprintf("  checked %d of %d, lowest -logLik %s  %s", k, gridn, nll(gridbest), elapsed()))
    },
    griddone=function(f){
      message(sprintf("  lowest -logLik %s, %s: the fit starts there (fit$startvalues)", nll(f), secs(now() - tstage)))
    },
    total=function() message(head, " ", col$bold(col$green("fitted")), " in ", secs(now() - t0))
  )
}

# whether the progress messages of verbose (stream "message") or printed output such as the
# coefficient table of the summary (stream "output") are coloured: option gcTMB.colour (TRUE or
# FALSE) if set; otherwise not with the environment variable NO_COLOR or in knitr; in the examples of
# the reference pages of pkgdown, which sets cli.num_colors and turns the colours into HTML; not with
# the stream diverted by sink (capture.output); in the console of RStudio or Positron, and in a
# terminal that supports colours. The vignettes turn on the colours on the pkgdown website by
# gcTMB.colour, and pkgdown turns them into HTML
usecolour <- function(stream=c("message", "output")){
  stream <- match.arg(stream)
  o <- gcTMBoption("gcTMB.colour")
  if (!is.null(o)) return(isTRUE(o))
  if (nzchar(Sys.getenv("NO_COLOR")) || isTRUE(getOption("knitr.in.progress"))) return(FALSE)
  if (identical(Sys.getenv("IN_PKGDOWN"), "true")) return(isTRUE(getOption("cli.num_colors", 1) > 1))
  diverted <- if (stream == "message") sink.number(type="message") != 2L else sink.number() != 0L
  if (diverted) return(FALSE)
  if (nzchar(Sys.getenv("RSTUDIO_CONSOLE_COLOR")) || nzchar(Sys.getenv("POSITRON"))) return(interactive())
  term <- Sys.getenv("TERM")
  isatty(if (stream == "message") stderr() else stdout()) && term != "dumb" && (nzchar(term) || nzchar(Sys.getenv("WT_SESSION")))
}

# functions that wrap text in ANSI colours, or leave it as it is without colour
progcolours <- function(colour){
  ansi <- function(code) if (colour) function(s) paste("\033[", code, "m", s, "\033[0m", sep="") else identity
  # orange is from the 256-colour palette, which RStudio, Positron and most terminals show
  list(green=ansi("32"), yellow=ansi("33"), orange=ansi("38;5;208"), red=ansi("31"), magenta=ansi("35"), cyan=ansi("36"), grey=ansi("90"),
       bold=ansi("1"))
}


# optimum of a truncated curve with the threshold b4 at a kink of the likelihood: alternately the other
# parameters with the coefficients i4 of b4 held, which is smooth, and all parameters, until the
# negative log-likelihood no longer decreases. With b4 at an observation time of its curve and the
# other parameters converged, the kink is the optimum in b4 and the fit is reported as converged.
thresholdopt <- function(obj, opt, i4, lower, upper, ctrl, dd, start, fix){
  best <- opt
  conditional <- FALSE
  for (k in 1:5){
    p <- best$par
    fn <- function(q){ p[-i4] <- q; obj$fn(p) }
    gr <- function(q){ p[-i4] <- q; as.vector(obj$gr(p))[-i4] }
    c1 <- tryCatch(nlminb(p[-i4], fn, gr, lower=lower[-i4], upper=upper[-i4], control=ctrl), error=function(e) NULL)
    improved <- FALSE
    if (!is.null(c1) && is.finite(c1$objective) && c1$objective < best$objective - 1e-10){
      p[-i4] <- c1$par
      best$par <- p
      best$objective <- c1$objective
      best$convergence <- c1$convergence
      best$message <- c1$message
      conditional <- TRUE
      improved <- TRUE
    }
    c2 <- tryCatch(nlminb(best$par, obj$fn, obj$gr, lower=lower, upper=upper, control=ctrl), error=function(e) NULL)
    if (!is.null(c2) && is.finite(c2$objective) && c2$objective < best$objective - 1e-10){
      best <- c2
      conditional <- FALSE
      improved <- TRUE
    }
    if (!improved || best$convergence == 0) break
  }
  obj$fn(best$par)
  # the threshold of each observation's curve at one of the observation times
  pv <- start
  pv[!fix] <- best$par[seq_len(sum(!fix))]
  b4 <- linkfun(dd$lnk[4], as.vector(dd$Xs[[4]] %*% pv[dd$npi == 4]), inverse=TRUE)
  corner <- any(abs(b4 - dd$x) <= 1e-6 * pmax(1, abs(dd$x)))
  if (conditional && best$convergence == 0 && corner){
    best$message <- "converged, with the threshold b4 at an observation time (a kink of the likelihood)"
  } else if (conditional){
    best$convergence <- 1L
  }
  best
}


# a warning when the variance function is 0 (or below) at some observations, at the parameters par
# (the fixed ones) of obj: their standard deviation is 0 and the likelihood not finite there, e.g.
# varPower of a fitted curve of 0, as a truncated curve at its start (t = b4). For varPower, whose
# starting power 0 gives 1 even where its covariate is 0, also at the power 1: the variance function
# can become 0 as soon as the power moves. The fit goes on: the optimiser may still find an informative
# fit, or fail. TRUE if it warned
zerovarwarn <- function(obj, par, variance, at="starting values"){
  gvat <- function(p) tryCatch({
    suppressWarnings(obj$fn(p))
    obj$report(obj$env$last.par)$gv
  }, error=function(e) NULL)
  gv <- gvat(par)
  bad <- sum(!is.na(gv) & gv <= 0)
  can <- FALSE
  if (bad == 0 && vartypeindex(variance) == 2){
    i <- names(par) == "var_par"
    if (any(i)){
      p1 <- par
      p1[i] <- 1
      g1 <- gvat(p1)
      bad <- sum(!is.na(g1) & g1 <= 0)
      can <- bad > 0
      gvat(par)
    }
  }
  if (bad == 0) return(FALSE)
  warning("the variance function ", if (can) "can be 0" else "is 0", " at ", bad, " observation", if (bad > 1) "s", " at the ", at,
          ": a power of a fitted curve that is 0, as a truncated curve at its start (t = b4), gives a standard deviation of 0 ",
          "there and a likelihood that is not finite, so the fit may fail; the optimiser is left to try. Fix: varConstPower(), ",
          "whose constant keeps the standard deviation above 0, or leave out the observations where the curve is 0.", call.=FALSE)
  TRUE
}

# the parts of sdreport used by the methods, without the covariance matrix of the estimates
# (control sdreport=FALSE): the estimates, the random effects at their conditional modes, and the
# correlation matrices of the random effects (as the ADREPORT corr), with NA standard errors;
# nosdrsummary gives the same table as summary of an sdreport
nosdreport <- function(obj, opt, terms){
  env <- obj$env
  r <- env$random
  # the conditional modes of the random effects at the estimates (not last.par.best, the best point
  # evaluated so far, which need not be the estimates)
  par.random <- if (!is.null(r)){
    # a failed fit (control onerror="warning") may not be evaluable at its estimates
    try(obj$fn(opt$par), silent=TRUE)
    env$last.par[r]
  } else numeric(0)
  pl <- env$parList(opt$par)
  toff <- 0
  corr <- unlist(lapply(terms, function(tm){
    np <- length(tm$pars)
    cr <- corrmatrix(pl$theta[toff + np + seq_len(np*(np - 1)/2)], np)
    toff <<- toff + np + np*(np - 1)/2
    as.vector(cr)
  }))
  np <- length(opt$par)
  structure(list(par.fixed=opt$par, par.random=par.random, cov.fixed=matrix(NA_real_, np, np),
                 pdHess=NA, corr=corr), class="nosdreport")
}

# the covariance matrix of the estimates of a fit with control sdreport=FALSE, computed as in the fit
# and stored in a copy of the fit, so that a method needing it several times computes it once; what
# names the method in the warning. Fits with the covariance, failed fits and fits modified by update()
# are returned unchanged
withsdreport <- function(object, what){
  if (!inherits(object$sdrl, "nosdreport") || !is.null(object$fiterror) || isTRUE(object$modified)) return(object)
  warning("the covariance matrix of the estimates is computed for ", what, ", as the model was fitted with ",
          "control sdreport=FALSE; computing it once in the fit, with sdreport=TRUE, saves computing it again ",
          "for each plot, prediction interval or standard error", call.=FALSE)
  obj <- object$obj
  sdr <- tryCatch(sdreport(obj, par.fixed=object$opt$par, hessian.fixed=if (is.null(obj$env$random)) obj$he(object$opt$par)),
                  error=function(e) NULL)
  if (!is.null(sdr)) object$sdrl <- sdr
  object
}

nosdrsummary <- function(object){
  est <- c(object$corr, object$par.fixed, object$par.random)
  nm <- c(rep("corr", length(object$corr)), names(object$par.fixed), rep("u", length(object$par.random)))
  matrix(c(est, rep(NA_real_, length(est))), ncol=2, dimnames=list(nm, c("Estimate", "Std. Error")))
}
