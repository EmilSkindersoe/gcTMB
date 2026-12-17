#' Build a gcTMB model by a selection algorithm
#'
#' \code{createmodel} builds the fixed effects of a model from a fitted gcTMB model by a selection
#' algorithm, chosen by \code{method}: \code{"drop"}, backward elimination of the terms of \code{fform};
#' \code{"scm"}, stepwise covariate modelling, forward inclusion and backward elimination of candidate
#' parameter-covariate relations; \code{"scm+"}, the faster variant SCM+ of it; \code{"cossac"}, which
#' chooses the relations to try from the random effects drawn from their conditional distribution, and
#' needs far fewer refits; and \code{"samba"}, which selects from such draws the covariates, the
#' correlations of the random effects, the variance function and the correlation of the residuals.
#'
#' \code{method = "drop"} is backward elimination by \code{\link{drop1.gcTMB}}: in each round, the model
#' is fitted again without each term of \code{fform} that can be removed, and one term is dropped,
#' until no more can be. With \code{criterion = "p"} (default) it is the term with the largest p-value of
#' the likelihood ratio test, if that p-value is above \code{p.drop}; with \code{criterion = "AIC"},
#' \code{"BIC"} or \code{"BICc"} the term whose removal lowers the criterion the most, if it lowers it at
#' all. As in \code{drop1}, the terms follow the principle of marginality at every round (a term goes only
#' once no other term of its parameter contains it, e.g. the main effects only after their interactions),
#' and each parameter b1-b5 is handled separately, so that a term can be dropped from b1 and stay on b2.
#' It is the natural method for a pre-specified model of a factorial design, e.g. \code{fform = b1 + b2
#' ~ Genotype*Treatment*Soil}.
#'
#' \code{method = "scm"} is stepwise covariate modelling (Jonsson & Karlsson 1998), for covariates
#' outside the design, whose relations with the parameters are not known in advance. The candidates are
#' the relations of \code{covariates}, a covariate (or an interaction) on a parameter, e.g. \code{b1:
#' Soil}. The forward search adds, in each step, the candidate whose likelihood ratio test against the
#' current model has the smallest p-value, if it is below \code{p.forward} (default 0.01), until none is;
#' the backward elimination then removes, in each step, the added relation with the largest p-value, if
#' it is above \code{p.backward} (default 0.001), until none is (the thresholds of Svensson & Jonsson
#' 2022, who do not name the test; here likelihood ratio tests). A factor enters a parameter as one
#' term, with all its levels, not as a yes/no covariate per level. The stricter backward threshold keeps
#' only the relations that hold up once all the others are in. The terms of \code{fform} of \code{fit}
#' form the base model and are never removed, unless they are among the candidates: a candidate already
#' in \code{fform} starts included, and can be removed in the backward elimination. An interaction is a
#' candidate only once the terms it contains are in the model on its parameter (in \code{fform} or added
#' before it), e.g. \code{b1: Soil:Treatment} after \code{b1: Soil} and \code{b1: Treatment}; none are
#' generated, only those listed in \code{covariates} are tried. In the backward elimination, marginality
#' holds as for \code{"drop"}. The relations of \code{exploratory} are searched only once the forward
#' search over the others (the structural ones) has ended; all may be removed in the backward elimination.
#'
#' \code{method = "scm+"} is SCM+ (Svensson & Jonsson 2022): SCM with adaptive scope reduction. The
#' first forward step tries all candidates, as SCM; from the second step on, the candidates not
#' significant at \code{p.forward} in an earlier step are set aside, and each step tries only the
#' others. When no candidate is left or none enters, the candidates set aside are tried again in one
#' step, all of them except those just tried against the same model; if one enters, those still set
#' aside are tried again, until none enters. The cheaper estimation settings of SCM+ (a cap on the
#' function evaluations relative to the base model) are not used: the refits start from the estimates
#' of the current model instead. Most steps then refit far fewer
#' candidates than SCM, which retries all of them in every step, with usually the same selection.
#'
#' \code{method = "cossac"} is COSSAC (Ayral et al. 2021). It alternates backward and forward steps,
#' and tries the relations one at a time, in the order of tests on the random effects of the current
#' model, which take no refit: the random effects are drawn \code{nsamples} times from their conditional
#' distribution given the data and averaged. A forward step tries the relations not in the model whose
#' test p-value is below \code{p.screen[1]} (default 0.3), the smallest first: a Pearson correlation test
#' between the random effects of the parameter and a numeric covariate, a one-way ANOVA for a factor
#' (for an interaction, the F test of the interaction over the terms it contains). A backward step tries
#' the candidate relations in the model whose p-value is above \code{p.screen[2]} (default 0.01), the
#' largest first: the t or F test of the relation in the linear regression of the individual parameters
#' (on the scale of the link) on all the terms of their parameter. Each relation tried is refitted, and
#' the first one that passes the likelihood ratio test (added at p < \code{p.forward}, removed at p >
#' \code{p.backward}) or, with \code{criterion = "AIC"}, \code{"BIC"} or \code{"BICc"}, lowers the
#' criterion, is accepted, and the next iteration starts from the new model with the step opposite to
#' the one accepted (the first with the backward step). A model fitted before is not fitted again, and a
#' move back to a model of the path is not tried (as in the example of the paper). The search stops when
#' neither step accepts a relation. The thresholds are those of the paper (and Monolix), 0.05 and 0.01.
#' The one extension of the paper is the interactions among the candidate relations.
#'
#' \code{method = "samba"} is SAMBA (Prague & Lavielle 2022). In each iteration k, the random effects
#' are drawn \code{nsamples} times from their conditional distribution under the current model and
#' averaged, and the components of the next model are selected from the draws, without refits
#' (\code{components}), by \code{criterion} (BICc by default, AIC or BIC): the covariates, by a linear
#' regression of the individual parameters (on the scale of the link) of each parameter with a random
#' intercept on the candidate relations, among all hierarchical subsets (an interaction only with the
#' terms it contains) for at most 10 candidates on a parameter, a stepwise search otherwise (penalty 2,
#' or log N for N individuals, per coefficient); the correlations of the random effects, as the blocks
#' of correlated random effects (\code{rform = b1 + b2 ~ 1 | ID} for a block, separate terms for
#' uncorrelated ones) that fit the random effects of these regressions best, with blocks of at most k
#' random effects in iteration k, so none in the first (penalty 2 or log N per covariance); and the
#' residual model, fitted to the residuals of the drawn curves (penalty 2, log N for BIC or log n for
#' BICc, with n observations, per parameter): the variance function among \code{variances}, by default
#' the error models of the paper that gcTMB has, constant, proportional (\code{varPower(fixed = 1)}),
#' combined1 (\code{varConstPower(fixed = list(power = 1))}) and exponential (the lognormal family);
#' the paper's combined2 is not available. The residual model of \code{fit} is a candidate too. The
#' model with the selected components is fitted, once, and the next iteration starts from it; the
#' search stops when the selection gives the current model again, which is the result, as in the paper
#' (or when it returns to a model fitted before, where the paper's procedure would cycle; the result is
#' then the last model). The extensions of the paper: the interactions among the candidate relations,
#' and the correlation of the residuals, selected jointly with the variance function among
#' \code{correlations} (with uncorrelated residuals and the correlation of \code{fit}), by default a
#' continuous-time AR(1) in the time variable within the grouping factor of the random effects, e.g.
#' \code{corCAR1(form = ~ DAS | Plant_ID)}. The residual
#' model is selected for the gaussian and lognormal families only, and the blocks only for random
#' intercepts on one grouping factor; the other structures of the starting model are kept.
#'
#' For \code{"cossac"} and \code{"samba"}, the starting model needs random effects (\code{rform}) on a
#' single grouping factor, the individuals of the methods (e.g. \code{rform = b1 + b2 ~ 1 | Plant_ID});
#' a model with several levels of random effects, such as plants and plots or \code{| Plot_ID/Plant_ID},
#' is an error. Select the covariates on a model with one grouping factor and add the other levels to
#' the result by \code{\link{refit}}, or use \code{"scm"} or \code{"scm+"}, which refit every
#' candidate. The random effects of a parameter are those of its random intercept, and the covariates
#' are taken at the levels of the grouping factor (their mean, or the most frequent level of a factor,
#' if they vary within a level, with a warning). The draws use the
#' Laplace approximation of the conditional distribution (normal, at the conditional modes), and are
#' random: use \code{set.seed()} for a reproducible path. The refits run one at a time, as each depends on
#' the one before.
#'
#' The relations on parameters without random effects (e.g. b3 of most models) cannot be informed by the
#' draws, and COSSAC and SAMBA leave them out, with a warning. To examine covariate effects on these
#' parameters as well, set \code{followup = "scm+"} (or \code{"scm"}): from the model that COSSAC or
#' SAMBA identified, SCM+ then searches the candidate relations on the parameters without random effects
#' by refits, with \code{p.forward} and \code{p.backward}, as in the Monolix implementation of COSSAC.
#' The result keeps the model identified by COSSAC or SAMBA alone in \code{identified}, and
#' \code{verbose} reports both.
#'
#' The terms of \code{mechanistic} are never removed, e.g. \code{mechanistic = list(b1 ~ Genotype)}
#' keeps the genotype on the asymptote, whatever its test; a term given there keeps also the terms it
#' contains, by marginality (\code{b1 ~ Genotype:Soil} keeps \code{Genotype} and \code{Soil} on b1). The
#' terms must be in \code{fform} of the fit. With the other methods it matters only for candidates
#' already in \code{fform}, as the other terms of \code{fform} are never removed anyway.
#'
#' The refits of each round or step of \code{"drop"}, \code{"scm"} and \code{"scm+"} run in parallel after \code{future::plan(future::multisession)} (see
#' \link{gcTMB_parallel}), as in \code{drop1}, and start from the estimates of the current model. A refit
#' that fails, or does not pass \code{\link{converged}}, is not considered in its step: its term is not
#' dropped or added in that step (it may be in a later one, from another starting point), and the path
#' notes it. If the starting model does not pass \code{converged()}, a warning says so, as its
#' log-likelihood may not be the maximum and the tests against it are then not reliable.
#'
#' The selection needs only the log-likelihoods of the refits, not their standard errors. To speed it up,
#' fit the starting model with \code{control = list(sdreport = FALSE)} (see \code{\link{gcTMBcontrol}}):
#' all refits of all rounds inherit it and skip the covariance matrix of the estimates, which saves about
#' a quarter of the time of each fit with random effects. The cost is a weaker check of the intermediate
#' models: \code{\link{converged}} cannot check that the Hessian is positive definite, so a refit at a flat
#' or non-identifiable optimum may be accepted in its round. The final model then has no standard errors
#' either; refit it with them, e.g. \code{refit(res$fit, control = modifyList(res$fit$control,
#' list(sdreport = TRUE)), startfrom = "fit")}, and check it with \code{converged()}.
#'
#' The tests and confidence intervals of the final model are optimistic: the terms were selected on the
#' same data, the dropped ones for their small effects and the added ones for their large effects, so the
#' p-values of the remaining terms are too small and their intervals too narrow (Ribbing & Jonsson 2004).
#' Treatment effects of interest belong in \code{fform}, pre-specified, not among the candidates.
#'
#' @param fit A gcTMB object, the result of \code{\link{gcTMB}}: the starting model. For \code{"drop"},
#'   with all candidate terms in \code{fform}; for the other methods, the base model, with random effects
#'   for \code{"cossac"} and \code{"samba"}.
#' @param method Character string. The algorithm: "drop" (default), backward elimination; "scm",
#'   stepwise covariate modelling; "scm+", SCM+; "cossac", COSSAC; "samba", SAMBA.
#' @param criterion Character string. For \code{method = "drop"}: "p" (default) drops the term with
#'   the largest likelihood ratio p-value above \code{p.drop}; "AIC", "BIC" or "BICc" (see
#'   \code{\link{criteria}}) the term whose removal lowers the criterion the most. For \code{"cossac"}:
#'   "p" (default) accepts by likelihood ratio tests, the others if the criterion decreases. For
#'   \code{"samba"}: "BICc" (default), "AIC" or "BIC" selects all components by that criterion, as in
#'   the paper; "p" is not available. \code{"scm"} and \code{"scm+"} use the p-values.
#' @param p.drop Numeric. With \code{method = "drop"} and \code{criterion = "p"}, a term is dropped only
#'   if its p-value is above \code{p.drop} (default 0.05).
#' @param mechanistic Formula, list of formulas or NULL. Terms that are never removed, by parameter, e.g.
#'   \code{list(b1 ~ Genotype, b2 ~ Treatment)}, or \code{b1 + b2 ~ Genotype} for both parameters,
#'   together with the terms they contain. A mechanistic term that is not in \code{fform} of \code{fit}
#'   is added to the base model, with the terms it contains, by a refit from the estimates of
#'   \code{fit}, and a warning says so; the selection starts from that model. NULL (default): all terms
#'   of \code{fform} may be removed (with \code{"drop"}), all candidates in \code{fform} (with the other
#'   methods).
#' @param covariates Character vector, formula, list of formulas or NULL. For all methods but
#'   \code{"drop"}, the candidate relations: the scope of the search, the largest model that each
#'   parameter can reach on top of the terms of \code{fform}; the selection searches between the base
#'   model and the base model with all of them. A character vector of terms puts each on every estimated
#'   parameter, e.g. \code{c("Genotype", "Soil", "Treatment", "Soil:Treatment", "Genotype:Treatment")}
#'   for the three covariates and two of their interactions (not Genotype:Soil); a term written
#'   \code{"b1: Soil"} is a candidate on that parameter only. In the same way, \code{~ Soil + Irrigation}
#'   puts each covariate on every estimated parameter, \code{b1 + b2 ~ Soil} on the parameters named,
#'   and a list of such formulas combines them, e.g. \code{list(b1 ~ Soil, b2 ~ Soil * Irrigation)}.
#'   Interactions are candidates only when listed, as \code{Soil:Irrigation} or by \code{*}, and enter
#'   only once the terms they contain are in the model on their parameter.
#' @param exploratory Character vector, formula, list of formulas or NULL. For \code{"scm"} and
#'   \code{"scm+"}, the relations of \code{covariates} searched only after the others, in the same form,
#'   e.g. \code{"b2: Soil"} or \code{b2 ~ Soil}. An interaction among the other candidates that contains
#'   an exploratory term is searched with the exploratory relations, as it could not enter before.
#'   NULL (default): all are searched together.
#' @param p.forward,p.backward Numeric or NULL. The thresholds of the likelihood ratio tests: a relation
#'   is added if its p-value is below \code{p.forward} and removed if it is above \code{p.backward}
#'   (also those of \code{followup}; for \code{"samba"}, only those of \code{followup}). NULL (default):
#'   0.01 and 0.001 for \code{"scm"} and \code{"scm+"}, 0.05 and 0.01 for \code{"cossac"} and
#'   \code{"samba"}, as in the paper and Monolix.
#' @param p.screen Numeric vector of length 2 or NULL. For \code{"cossac"}, the thresholds of the tests on
#'   the random effects: a relation is tried in the forward step if its p-value is below
#'   \code{p.screen[1]}, in the backward step if it is above \code{p.screen[2]}. NULL (default): c(0.3, 0.01).
#' @param nsamples Integer or NULL. For \code{"cossac"} and \code{"samba"}, the number of draws of the
#'   random effects from their conditional distribution, averaged for the tests and the selection.
#'   NULL (default): 10.
#' @param components Character vector or NULL. For \code{"samba"}, the components to select, some of
#'   "covariates", "ranef" (the correlations of the random effects), "variance" (the variance function)
#'   and "autocorrelation" (the correlation of the residuals). NULL (default): "covariates" when
#'   \code{covariates} is given, "ranef", "variance" and "autocorrelation".
#' @param variances,correlations Lists or NULL. For \code{"samba"}, the candidate variance functions
#'   and correlation structures of the residuals, as for \code{\link{gcTMB}}, e.g.
#'   \code{variances = list(varPower(), varIdent(form = ~ 1 | DAS))} and
#'   \code{correlations = list(corCAR1(form = ~ DAS | Plant_ID))}; \code{NULL} in \code{variances} is
#'   a constant variance, \code{"lognormal"} the exponential error model; names label them, e.g.
#'   \code{list(power = varPower())}. They are fitted to the residuals of the drawn curves (variance
#'   functions of \code{rate(.)} are not available there). \code{variances = NULL} (default): the
#'   error models of the paper (see Details); \code{correlations = NULL} (default): uncorrelated
#'   residuals, the correlation of \code{fit} if it has one, and \code{corCAR1} in the time variable of
#'   the model within the grouping factor of the random effects.
#' @param followup Character string or NULL. For \code{"cossac"} and \code{"samba"}: "scm+" (or "scm")
#'   searches the candidate relations on the parameters without random effects by SCM+ (or SCM) from the
#'   model they identified, to examine covariate effects outside the parameters with random effects;
#'   NULL or "none" (default): none, and those relations are left out.
#' @param maxsteps Integer. The largest number of terms to drop (\code{"drop"}), to add in the forward
#'   search (\code{"scm"}, \code{"scm+"}), of relations accepted (\code{"cossac"}) or of iterations
#'   (\code{"samba"}); default no limit.
#' @param progress Logical. Show a progress bar for the refits of each round (TRUE, the default; never
#'   while a document is knitted, where the bar cannot redraw itself).
#' @param ncores Whole number or NULL. The number of background workers for the refits, started once
#'   and kept for all the rounds: 1 runs them one after another without asking, NULL (default) leaves it
#'   to the plan of future, the option \code{gcTMB.parallel} or the question, asked for each round that
#'   would take more than a minute; see \link{gcTMB_parallel}.
#' @param verbose Logical. Report each round, step or iteration by a message: what was tried, its test
#'   or criterion, and what was dropped, added or kept (TRUE, the default; FALSE for none). It was called
#'   \code{trace} up to version 0.2.12, which still works, with a warning.
#' @param x,digits,... For \code{print}: the result (or its summary) and the number of significant
#'   digits; \code{...} is not used.
#' @param object For \code{summary}: the result of \code{createmodel}.
#' @param top Whole number, Inf or NULL. For \code{summary}: the largest number of candidate models shown
#'   for each step (and, for \code{"samba"}, for each of its tables), the one taken always among them;
#'   the others are counted below the table. Default 10; Inf or NULL for all of them.
#'
#' @return An object of class \code{gcTMBcreatemodel}, a list with \code{fit}, the final model, and
#'   \code{path}, a data frame with a row for the starting model (\code{<start>}) and one for each
#'   round or step. For \code{"drop"}: the term dropped (as the rows of \code{drop1}, e.g.
#'   \code{"b1: Soil:Genotype"}), its number of coefficients (Df), likelihood ratio statistic (LR) and
#'   p-value (Pr(>LR)) against the model of the round before, the log-likelihood, AIC, BIC and BICc of the
#'   model after the round, and its \code{fform} in short; \code{drop1}, the \code{drop1} table of each
#'   round, including the last one, where nothing was dropped. For \code{"scm"} and \code{"scm+"}, the path has the columns \code{Step} (\code{"forward"},
#'   \code{"retest"} for a forward step that tried again the candidates set aside, or
#'   \code{"backward"}) and \code{Term}, the relation added or removed, before the same columns; and
#'   \code{steps} holds the table of each step, named e.g. \code{"forward 2"} or \code{"backward 1"}: the
#'   \code{drop1} tables of the backward steps, and in the forward steps a table of the candidates
#'   added one at a time, with the same columns (Df and LR of the added term). The refits of the steps
#'   are not kept, only their \code{fform} in short, in the attribute \code{"fforms"} of each table and in
#'   the column \code{fform} of the path: \code{refit()} gives back any model of the path. Also \code{notes}, the refits that failed or did not converge in each step;
#'   \code{method}, \code{criterion}, \code{p.drop} or \code{p.forward} and \code{p.backward},
#'   \code{mechanistic}, the candidate relations \code{covariates} and \code{exploratory}, and
#'   \code{stop}, why the search stopped. For \code{"cossac"}, the path has the accepted relations
#'   (\code{Step} \code{"forward"} or \code{"backward"}, and e.g.
#'   \code{"SCM+ forward"} for \code{followup}); \code{steps} holds, for each iteration, the relations
#'   tried in order, with the p-value of their test on the random effects (\code{p.screen}), their
#'   likelihood ratio test and criteria, and whether the fit was new or fitted before, and the tests of
#'   all relations in its attribute \code{"screen"}; also \code{runs}, the number of refits. For
#'   \code{"samba"}, the path has a row for each iteration with what it changed (\code{Term}), and the
#'   columns \code{ranef} (the blocks of correlated random effects), \code{variance} and
#'   \code{correlation}; \code{steps} holds for each iteration the covariate models evaluated for each
#'   parameter, the blocks, and the residual models, by criterion; \code{selected} is the row of the path
#'   of the model SAMBA chose; \code{components}. For both, \code{identified} is the model identified by
#'   COSSAC or SAMBA alone (before \code{followup}), \code{scm} the relations on parameters without
#'   random effects, and \code{followup}. \code{print} shows the path as a table.
#'
#'   \code{summary} gives the history of the selection, an object of class
#'   \code{summary.gcTMBcreatemodel}: for each round, step or iteration in order, the candidate models
#'   with their test (Df, LR, Pr(>LR)), screening p-value (\code{"cossac"}) or criterion, and what became
#'   of them (\code{Outcome}): taken (\code{"dropped"}, \code{"added"}, \code{"removed"}, or for SAMBA
#'   \code{"selected"}), discarded (\code{"kept"}, \code{"not added"}, \code{"not selected"}),
#'   \code{"failed"} (the refit failed or did not converge), or not fitted (\code{"not tried"}, as COSSAC
#'   accepted a relation before it; \code{"screened out"} by its test on the random effects; \code{"on
#'   the path"}, a model fitted before). The one taken comes first in each step, then the others in the
#'   order of the decision. Each step ends with what it did, after \code{=>}. In a console that shows
#'   colours, the models taken are green, the discarded ones red, failed refits yellow and models not
#'   fitted grey. The table of all the candidates is in \code{$history} (columns \code{Step},
#'   \code{Component} for the tables of a SAMBA iteration, \code{Candidate}, \code{Df}, \code{LR},
#'   \code{Pr(>LR)}, \code{p.screen}, \code{criterion} and \code{Outcome}), and what each step did in
#'   \code{$results}.
#' @references Jonsson EN, Karlsson MO (1998). Automated covariate model building within NONMEM.
#'   Pharmaceutical Research 15:1463-1468.
#'
#'   Svensson RJ, Jonsson EN (2022). Efficient and relevant stepwise covariate model building for
#'   pharmacometrics. CPT: Pharmacometrics & Systems Pharmacology 11:1210-1222.
#'
#'   Ayral G, Si Abdallah J-F, Magnard C, Chauvin J (2021). A novel method based on unbiased correlations
#'   tests for covariate selection in nonlinear mixed effects models: the COSSAC approach. CPT:
#'   Pharmacometrics & Systems Pharmacology 10:318-329.
#'
#'   Prague M, Lavielle M (2022). SAMBA: a novel method for fast automatic model building in nonlinear
#'   mixed-effects models. CPT: Pharmacometrics & Systems Pharmacology 11:161-172.
#'
#'   Ribbing J, Jonsson EN (2004). Power, selection bias and predictive performance of the population
#'   pharmacokinetic covariate model. Journal of Pharmacokinetics and Pharmacodynamics 31:109-134.
#' @seealso \code{\link{drop1.gcTMB}} for a single round, \code{\link{anova.gcTMB}} to compare two fits.
#'
#' @examples
#' FabaHeights25$trt <- factor(FabaHeights25$Treatment)
#' fit <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ trt, data = FabaHeights25)
#' cm <- createmodel(fit)
#' cm
#' # every candidate model of each round, which one was dropped, and which were kept
#' summary(cm)
#' cm$fit
#' # by BIC, keeping the treatment on b1
#' createmodel(fit, criterion = "BIC", mechanistic = b1 ~ trt)
#' # stepwise covariate modelling from the model without covariates
#' fit0 <- gcTMB(Height ~ DAS, data = FabaHeights25)
#' createmodel(fit0, method = "scm+", covariates = ~ trt)
#' \dontrun{
#' # a factorial design, the refits of each round in parallel
#' future::plan(future::multisession)
#' fitf <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Genotype * Treatment * Soil,
#'               rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights26)
#' createmodel(fitf, mechanistic = b1 + b2 ~ Genotype)
#' # the genotype as design, the soil and the irrigation as candidate covariates
#' fitg <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Genotype,
#'               rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights26)
#' createmodel(fitg, method = "scm+", covariates = b1 + b2 ~ Soil * Treatment)
#' # the same as terms: all of them on every estimated parameter, and Genotype:Treatment, but not
#' # Genotype:Soil; the genotype stays on b1 and b2
#' createmodel(fitg, method = "scm+", mechanistic = b1 + b2 ~ Genotype,
#'             covariates = c("Soil", "Treatment", "Soil:Treatment", "Genotype:Treatment"))
#' future::plan(future::sequential)
#' # from the random effects: COSSAC and SAMBA
#' set.seed(1)
#' createmodel(fitg, method = "cossac", covariates = b1 + b2 ~ Soil * Treatment)
#' createmodel(fitg, method = "samba", covariates = b1 + b2 ~ Soil * Treatment)
#' # covariates on b3 (no random effects) as well, by SCM+ from the model of COSSAC
#' createmodel(fitg, method = "cossac", covariates = ~ Soil * Treatment, followup = "scm+")
#' }
#' @export
createmodel <- function(fit, method=c("drop", "scm", "scm+", "cossac", "samba"), criterion=c("p", "AIC", "BIC", "BICc"),
                        p.drop=0.05, mechanistic=NULL, covariates=NULL, exploratory=NULL, p.forward=NULL, p.backward=NULL,
                        p.screen=NULL, nsamples=NULL, components=NULL, variances=NULL, correlations=NULL, followup=NULL,
                        maxsteps=Inf, progress=TRUE, verbose=TRUE, ncores=NULL, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "createmodel"))) return(eval.parent(cl))
  dots <- match.call(expand.dots=FALSE)$...
  # trace, the name of verbose up to version 0.2.12
  if ("trace" %in% names(dots)){
    if (missing(verbose)) verbose <- eval(dots$trace, parent.frame())
    dots$trace <- NULL
    warning("trace is now called verbose; use verbose = ", deparse1(verbose), ".", call.=FALSE)
  }
  warnunused(dots, "createmodel")
  method <- match.arg(method)
  if (!inherits(fit, "gcTMB")) stop("fit must be a gcTMB object, the result of gcTMB().", call.=FALSE)
  # SAMBA selects by a criterion, BICc by default as in the paper
  if (method == "samba" && missing(criterion)) criterion <- "BICc"
  criterion <- match.arg(criterion)
  if (method == "samba" && criterion == "p")
    stop("method = \"samba\" selects by criterion = \"AIC\", \"BIC\" or \"BICc\" (default), as in the paper; \"p\" is for the other methods.", call.=FALSE)
  if (!is.numeric(maxsteps) || length(maxsteps) != 1 || is.na(maxsteps) || maxsteps < 0)
    stop("maxsteps must be a non-negative number.", call.=FALSE)
  if (!is.logical(verbose) || length(verbose) != 1 || is.na(verbose)) stop("verbose must be TRUE or FALSE.", call.=FALSE)
  if (isTRUE(fit$modified)) stop("the parameters of this model were set by update(), not estimated; createmodel() needs a fitted model.", call.=FALSE)
  env <- parent.frame()
  # the workers of the call (ncores), restored at its end
  restoreplan <- usencores(ncores)
  on.exit(restoreplan(), add=TRUE)
  # the arguments given that the method does not use
  given <- c(p.drop=!missing(p.drop), covariates=!is.null(covariates), exploratory=!is.null(exploratory),
             p.forward=!is.null(p.forward), p.backward=!is.null(p.backward), p.screen=!is.null(p.screen), nsamples=!is.null(nsamples),
             components=!is.null(components), variances=!is.null(variances), correlations=!is.null(correlations), followup=!is.null(followup))
  uses <- list(drop=c("p.drop"), scm=c("covariates", "exploratory", "p.forward", "p.backward"),
               "scm+"=c("covariates", "exploratory", "p.forward", "p.backward"),
               cossac=c("covariates", "p.forward", "p.backward", "p.screen", "nsamples", "followup"),
               samba=c("covariates", "p.forward", "p.backward", "nsamples", "components", "variances", "correlations", "followup"))
  bad <- setdiff(names(given)[given], uses[[method]])
  if (length(bad) > 0){
    owners <- vapply(bad, function(a) paste0("\"", names(uses)[vapply(uses, function(u) a %in% u, logical(1))], "\"", collapse=", "), character(1))
    stop(paste0(bad, " (an argument of method = ", owners, ")", collapse="; "), if (length(bad) == 1) " is" else " are",
         " not used by method = \"", method, "\".", call.=FALSE)
  }
  if (!is.null(nsamples) && (!is.numeric(nsamples) || length(nsamples) != 1 || is.na(nsamples) || nsamples < 1 || nsamples != round(nsamples)))
    stop("nsamples must be a whole number of at least 1.", call.=FALSE)
  if (is.null(nsamples)) nsamples <- 10
  if (!is.null(followup)){
    if (!is.character(followup) || length(followup) != 1 || !(followup %in% c("none", "scm", "scm+")))
      stop("followup must be \"none\", \"scm\" or \"scm+\".", call.=FALSE)
    if (followup == "none") followup <- NULL
  }
  # mechanistic terms that are not in the model: added to the base model, with a warning
  fit <- addmechanistic(fit, mechanistic, env, progress, verbose)
  if (method %in% c("scm", "scm+")){
    if (criterion != "p") stop("method = \"", method, "\" selects by likelihood ratio tests; criterion is an argument of methods \"drop\", \"cossac\" and \"samba\".", call.=FALSE)
    return(createscm(fit, method, covariates, exploratory, mechanistic, p.forward, p.backward, maxsteps, progress, verbose, env,
                     match.call()))
  }
  if (method == "cossac")
    return(createcossac(fit, covariates, mechanistic, criterion, p.forward, p.backward, p.screen, nsamples, followup, maxsteps,
                        progress, verbose, env, match.call()))
  if (method == "samba")
    return(createsamba(fit, covariates, mechanistic, criterion, p.forward, p.backward, nsamples, components, followup, maxsteps,
                       progress, verbose, env, match.call(),
                       variances=residcands(substitute(variances), variances, "variances", "varFunc"),
                       correlations=residcands(substitute(correlations), correlations, "correlations", "corStruct")))
  if (!is.numeric(p.drop) || length(p.drop) != 1 || is.na(p.drop) || p.drop < 0 || p.drop >= 1)
    stop("p.drop must be a single number in [0, 1).", call.=FALSE)
  keep <- mechanisticterms(mechanistic, fit)
  startcheck(fit)

  b <- backwardelim(fit, function(n) !termkey(n) %in% keep, criterion, p.drop, "p.drop", maxsteps, progress, verbose, env, "Round")
  stopwhy <- if (identical(b$code, "nothing")) "no term of fform can be dropped" else
    if (identical(b$code, "empty")) "no term left to drop (the others are mechanistic or contain them)" else b$stop
  path <- do.call(rbind, c(list(startrow(fit, list(Dropped="<start>"))), b$rows))
  rownames(path) <- NULL
  structure(list(fit=b$fit, path=path, drop1=b$tables, notes=b$notes, method=method, criterion=criterion,
                 p.drop=p.drop, mechanistic=mechanistic, stop=stopwhy, call=match.call()),
            class="gcTMBcreatemodel")
}

# the warning for a starting model that does not pass converged()
startcheck <- function(fit){
  if (!isTRUE(converged(fit)))
    warning("the starting model does not pass converged(): its log-likelihood may not be the maximum, and the tests against it are not reliable; refit it, e.g. with control = list(restart = TRUE).", call.=FALSE)
}

# the row of the path for the starting model, after the columns of first (a list)
startrow <- function(fit, first){
  ll <- logLik(fit)
  k <- attr(ll, "df")
  n <- nobs(fit)
  L <- as.numeric(ll)
  data.frame(first, Df=NA_real_, LR=NA_real_, "Pr(>LR)"=NA_real_, logLik=L, AIC=-2*L + 2*k, BIC=-2*L + log(n)*k,
             BICc=-2*L + bicpenalty(fit, k, n), fform=fformcompact(fit$fform), check.names=FALSE, stringsAsFactors=FALSE)
}

# backward elimination from the fit current by drop1(): in each round, the terms that drop1 can remove
# and for which allowed(names) is TRUE are refitted without, and one is dropped by criterion (with
# "p", the largest p-value above p.drop, whose name in messages is pname), until none is or maxsteps
# terms are dropped. label names the rounds in the messages and notes. A list with fit, the final
# model; rows, the rows of the path (column Dropped); tables, the drop1 tables; notes; stop, why it
# stopped, or code "nothing" (no term in fform can be dropped at all) or "empty" (none allowed)
backwardelim <- function(current, allowed, criterion, p.drop, pname, maxsteps, progress, trace, env, label){
  rows <- list()
  tables <- list()
  notes <- list()
  stopwhy <- NULL
  code <- NULL
  round <- 0
  repeat {
    all <- names(drop1candidates(current))
    cands <- all[allowed(all)]
    if (length(cands) == 0){
      code <- if (round == 0 && length(all) == 0) "nothing" else "empty"
      break
    }
    if (round >= maxsteps){
      stopwhy <- paste("maxsteps =", maxsteps, "reached")
      break
    }
    round <- round + 1
    # in the caller's environment, so that drop1 finds the data and the other arguments of the calls
    d <- eval(quote(drop1(.createmodel.fit, scope=.createmodel.scope, progress=.createmodel.progress)),
              list(.createmodel.fit=current, .createmodel.scope=cands, .createmodel.progress=progress), env)
    tables[[round]] <- nofits(d)
    rn <- rownames(d)
    fits <- attr(d, "fits")
    tl <- rn[-1]
    ok <- vapply(tl, function(t) inherits(fits[[t]], "gcTMB"), logical(1)) & d$converged[-1] == "yes"
    if (any(!ok)){
      bad <- tl[!ok]
      notes[[paste(tolower(label), round)]] <- bad
      if (trace) vfailed(paste(label, round), fits[bad], bad)
    }
    sel <- NA_integer_
    if (criterion == "p"){
      p <- d[["Pr(>LR)"]][-1]
      ok <- ok & is.finite(p)
      if (any(ok)){
        i <- which(ok)[which.max(p[ok])]
        if (p[i] > p.drop) sel <- i
      }
    } else {
      cr <- d[[criterion]]
      ok <- ok & is.finite(cr[-1])
      if (any(ok)){
        i <- which(ok)[which.min(cr[-1][ok])]
        if (cr[i + 1] < cr[1]) sel <- i
      }
    }
    if (is.na(sel)){
      stopwhy <- if (!any(ok)) paste("no refit of the last", tolower(label), "converged") else if (criterion == "p")
        paste("all p-values are at most", pname, "=", p.drop) else paste("no removal lowers", criterion)
      if (trace) message(label, " ", round, ": nothing dropped (", stopwhy, ").")
      break
    }
    term <- tl[sel]
    current <- fits[[term]]
    rows[[length(rows) + 1]] <- data.frame(Dropped=term, Df=d$Df[sel + 1], LR=d$LR[sel + 1], "Pr(>LR)"=d[["Pr(>LR)"]][sel + 1],
                                           logLik=d$logLik[sel + 1], AIC=d$AIC[sel + 1], BIC=d$BIC[sel + 1], BICc=d$BICc[sel + 1],
                                           fform=attr(d, "fforms")[[term]], check.names=FALSE, stringsAsFactors=FALSE)
    if (trace) message(label, " ", round, ": dropped ", term, if (criterion == "p") paste0(" (p = ", format.pval(d[["Pr(>LR)"]][sel + 1], digits=3), ")")
                       else paste0(" (", criterion, " ", format(d[[criterion]][sel + 1], digits=6), ")"))
  }
  list(fit=current, rows=rows, tables=tables, notes=notes, stop=stopwhy, code=code)
}

# stepwise covariate modelling, method "scm" or "scm+" of createmodel: forward inclusion of the
# relations of covariates (exploratory ones after the others), with adaptive scope reduction for
# "scm+", then backward elimination of the relations of covariates in the model
createscm <- function(fit, method, covariates, exploratory, mechanistic, p.forward, p.backward, maxsteps, progress, trace, env, call, check=TRUE){
  plus <- method == "scm+"
  if (is.null(p.forward)) p.forward <- 0.01
  if (is.null(p.backward)) p.backward <- 0.001
  for (a in c("p.forward", "p.backward")){
    v <- get(a)
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v <= 0 || v >= 1)
      stop(a, " must be a single number in (0, 1).", call.=FALSE)
  }
  if (is.null(covariates))
    stop("method = \"", method, "\" needs the candidate relations in covariates, e.g. covariates = ~ Soil + Treatment.", call.=FALSE)
  cov <- relationkeys(covariates, fit, "covariates")
  if (length(cov) == 0) stop("covariates gives no candidate relation.", call.=FALSE)
  expl <- relationkeys(exploratory, fit, "exploratory")
  bad <- setdiff(names(expl), names(cov))
  if (length(bad) > 0) stop("the exploratory relations ", paste(expl[bad], collapse=", "), " are not among covariates.", call.=FALSE)
  # an interaction that contains an exploratory term could never enter in the first stage, so it is
  # searched with the exploratory relations
  if (length(expl) > 0){
    move <- setdiff(names(cov), names(expl))
    move <- move[vapply(move, function(k) any(subterms(k) %in% names(expl)), logical(1))]
    if (length(move) > 0){
      expl <- c(expl, cov[move])
      if (trace) vmessage("Searched with the exploratory relations, as they contain an exploratory term: ", paste(cov[move], collapse=", "), ".")
    }
  }
  mech <- mechanisticterms(mechanistic, fit)
  checkcovdata(cov, fit, env)
  start <- fformkeys(fit)
  never <- names(cov)[!vapply(names(cov), function(k) all(subterms(k) %in% c(start, names(cov))), logical(1))]
  if (length(never) > 0)
    warning("these interactions can never enter, as a term they contain is neither in fform nor among covariates: ",
            paste(cov[never], collapse=", "), ".", call.=FALSE)
  if (check) startcheck(fit)

  current <- fit
  rows <- list(startrow(fit, list(Step="<start>", Term="")))
  steps <- list()
  notes <- list()
  stopwhy <- character()
  structural <- setdiff(names(cov), names(expl))
  stages <- list(structural=structural, exploratory=names(expl))
  stages <- stages[vapply(stages, length, integer(1)) > 0]
  fstep <- 0
  added <- 0
  for (sname in names(stages)){
    stage <- stages[[sname]]
    setaside <- character()
    # the candidates already tried against the current model, whose tests are known
    tested <- character()
    retest <- FALSE
    why <- NULL
    repeat {
      cur <- fformkeys(current)
      pool <- stage[!stage %in% cur & vapply(stage, function(k) all(subterms(k) %in% cur), logical(1))]
      scope <- if (plus && !retest) setdiff(pool, setaside) else setdiff(pool, tested)
      if (length(scope) == 0){
        if (plus && !retest && length(setdiff(pool, tested)) > 0){
          retest <- TRUE
          next
        }
        why <- "no candidate left"
        break
      }
      if (added >= maxsteps){
        why <- paste("maxsteps =", maxsteps, "reached")
        break
      }
      fstep <- fstep + 1
      tab <- addtable(current, cov[scope], env, progress)
      attr(tab, "retest") <- retest
      steps[[paste("forward", fstep)]] <- nofits(tab)
      tl <- rownames(tab)[-1]
      fits <- attr(tab, "fits")
      p <- tab[["Pr(>LR)"]][-1]
      ok <- tab$converged[-1] == "yes" & is.finite(p)
      if (any(tab$converged[-1] != "yes")){
        nb <- tl[tab$converged[-1] != "yes"]
        notes[[paste("forward step", fstep)]] <- nb
        if (trace) vfailed(paste("Forward step", fstep), fits[nb], nb)
      }
      # SCM+: the candidates not significant in this step are set aside for the next ones
      if (plus) setaside <- union(setaside, scope[ok & p >= p.forward])
      sel <- NA_integer_
      if (any(ok)){
        i <- which(ok)[which.min(p[ok])]
        if (p[i] < p.forward) sel <- i
      }
      if (is.na(sel)){
        tested <- union(tested, scope)
        if (plus && !retest && length(setdiff(pool, tested)) > 0){
          if (trace) message("Forward step ", fstep, ": nothing added; the candidates set aside are tried again.")
          retest <- TRUE
          next
        }
        why <- if (!any(ok)) "no refit of the last forward step converged" else paste("no p-value below p.forward =", p.forward)
        if (trace) message("Forward step ", fstep, ": nothing added (", why, ").")
        break
      }
      term <- tl[sel]
      setaside <- setdiff(setaside, scope[sel])
      current <- fits[[term]]
      added <- added + 1
      rows[[length(rows) + 1]] <- data.frame(Step=if (retest) "retest" else "forward", Term=term, Df=tab$Df[sel + 1], LR=tab$LR[sel + 1],
                                             "Pr(>LR)"=p[sel], logLik=tab$logLik[sel + 1], AIC=tab$AIC[sel + 1], BIC=tab$BIC[sel + 1],
                                             BICc=tab$BICc[sel + 1], fform=attr(tab, "fforms")[[term]], check.names=FALSE, stringsAsFactors=FALSE)
      if (trace) message("Forward step ", fstep, ": added ", term, " (p = ", format.pval(p[sel], digits=3), ")",
                         if (plus && length(setaside) > 0) paste0("; set aside: ", length(setaside)))
      retest <- FALSE
      tested <- character()
    }
    stopwhy[[if (length(stages) > 1) paste0("forward (", sname, ")") else "forward"]] <- why
  }

  # backward elimination of the candidate relations in the model, mechanistic ones excepted
  removable <- setdiff(names(cov), mech)
  b <- backwardelim(current, function(n) termkey(n) %in% removable, "p", p.backward, "p.backward", Inf, progress, trace, env, "Backward step")
  stopwhy[["backward"]] <- if (!is.null(b$code)) "no candidate relation in the model can be removed" else b$stop
  for (r in b$rows){
    rows[[length(rows) + 1]] <- data.frame(Step="backward", Term=r$Dropped, r[-1], check.names=FALSE, stringsAsFactors=FALSE)
  }
  names(b$tables) <- if (length(b$tables) > 0) paste("backward", seq_along(b$tables))
  path <- do.call(rbind, rows)
  rownames(path) <- NULL
  structure(list(fit=b$fit, path=path, steps=c(steps, b$tables), notes=c(notes, b$notes), method=method, criterion="p",
                 p.forward=p.forward, p.backward=p.backward, mechanistic=mechanistic, covariates=unname(cov),
                 exploratory=unname(expl), stop=stopwhy, call=call),
            class="gcTMBcreatemodel")
}

# a step table without the refits in its attribute "fits": createmodel() keeps only their fform (in
# the attribute "fforms"), and refit() gives the models back
nofits <- function(tab){
  attr(tab, "fits") <- NULL
  tab
}

# the table of a forward step of SCM: the fit object refitted with each relation of add (named
# "bp: term") added, with the columns of drop1 for the added term (Df and LR of the larger model
# against object), and the refits in the attribute "fits", their fform in short in "fforms"
addtable <- function(object, add, env, progress){
  rhs <- object$fform
  nrhs <- lapply(add, function(a){
    p <- as.integer(substr(a, 2, 2))
    tt <- terms(rhs[[p]])
    new <- stats::reformulate(c(attr(tt, "term.labels"), sub("^b[1-5]: ", "", a)), intercept=attr(tt, "intercept") == 1)
    environment(new) <- environment(rhs[[p]])
    nr <- rhs
    nr[[p]] <- new
    nr
  })
  names(nrhs) <- add
  fits <- refitfforms(object, lapply(nrhs, fformcall), env, progress)
  ll0 <- logLik(object)
  k0 <- attr(ll0, "df")
  rows <- list(drop1row(object, ll0, k0))
  conv <- if (isTRUE(converged(object))) "yes" else "no"
  reasons <- list()
  for (i in seq_along(fits)){
    f <- fits[[i]]
    if (!inherits(f, "gcTMB")){
      rows[[i + 1]] <- c(Df=NA, logLik=NA, AIC=NA, BIC=NA, BICc=NA, LR=NA, p=NA)
      conv <- c(conv, "no")
      reasons[[add[i]]] <- f
      next
    }
    r <- drop1row(f, ll0, k0)
    # the larger model against object: the signs of drop1 turned
    df <- attr(logLik(f), "df") - k0
    lr <- 2*(r[["logLik"]] - as.numeric(ll0))
    r[["Df"]] <- if (df > 0) df else NA
    r[["LR"]] <- if (df > 0) lr else NA
    r[["p"]] <- if (df > 0) pchisq(max(lr, 0), df, lower.tail=FALSE) else NA
    rows[[i + 1]] <- r
    cv <- converged(f)
    conv <- c(conv, if (isTRUE(cv)) "yes" else "no")
    if (!isTRUE(cv)) reasons[[add[i]]] <- attr(cv, "reasons")
  }
  m <- do.call(rbind, rows)
  tab <- data.frame(Df=m[, "Df"], logLik=m[, "logLik"], AIC=m[, "AIC"], BIC=m[, "BIC"], BICc=m[, "BICc"],
                    LR=m[, "LR"], "Pr(>LR)"=m[, "p"], converged=conv, row.names=c("<none>", add), check.names=FALSE)
  structure(tab, fits=fits, reasons=reasons, fforms=vapply(nrhs, fformcompact, character(1)))
}

# the candidate relations of a formula or list of formulas as covariates of createmodel (~ terms for
# every estimated parameter, b1 + b2 ~ terms for those named): a character vector "bp: term" named by
# termkey; what names the argument in errors
relationkeys <- function(spec, fit, what){
  if (is.null(spec)) return(character())
  est <- paste0("b", estimatedparams(fit))
  # a character vector: terms for every estimated parameter, e.g. c("Soil", "Soil:Treatment"), or for
  # one parameter, e.g. "b1: Soil"
  if (is.character(spec)){
    spec <- trimws(spec)
    if (length(spec) == 0 || any(is.na(spec) | spec == ""))
      stop(what, " must not contain empty or missing terms.", call.=FALSE)
    one <- grepl("^b[1-5][[:space:]]*:", spec) & !grepl("^b[1-5][[:space:]]*:[[:space:]]*$", spec)
    spec <- lapply(seq_along(spec), function(i){
      rhs <- if (one[i]) sub("^b[1-5][[:space:]]*:[[:space:]]*", "", spec[i]) else spec[i]
      f <- tryCatch(stats::as.formula(paste("~", rhs)), error=function(e)
        stop("\"", spec[i], "\" in ", what, " is not a term, e.g. \"Soil\" or \"Soil:Treatment\".", call.=FALSE))
      if (one[i]) f <- stats::as.formula(call("~", as.name(sub("[[:space:]]*:.*$", "", spec[i])), f[[2]]))
      f
    })
  }
  if (inherits(spec, "formula")) spec <- list(spec)
  if (!is.list(spec) || !all(vapply(spec, inherits, logical(1), "formula")))
    stop(what, " must be a character vector of terms, a formula or a list of formulas, e.g. c(\"Soil\", \"Treatment\", ",
         "\"Soil:Treatment\"), ~ Soil + Treatment or list(b1 ~ Soil, b2 ~ Treatment).", call.=FALSE)
  out <- character()
  for (f in spec){
    if (length(f) == 3){
      ps <- all.vars(f[[2]])
      if (length(ps) == 0 || !all(ps %in% paste0("b", 1:5)))
        stop("the left-hand side of a formula of ", what, " must name parameters b1-b5, e.g. b1 + b2 ~ Soil.", call.=FALSE)
      fx <- setdiff(ps, est)
      if (length(fx) > 0)
        stop("the parameters ", paste(fx, collapse=", "), " in ", what, " are fixed (or not used by the model) and cannot take covariates.", call.=FALSE)
      rhs <- f[[3]]
    } else {
      ps <- est
      rhs <- f[[2]]
    }
    labs <- attr(terms(stats::as.formula(call("~", rhs))), "term.labels")
    for (p in ps) for (lab in labs){
      s <- paste0(p, ": ", lab)
      out[termkey(s)] <- s
    }
  }
  out
}

# the parameters (1-5) with estimated coefficients
estimatedparams <- function(fit){
  npi <- rep(1:5, vapply(fit$Xs, ncol, integer(1)))
  which(vapply(1:5, function(p) any(!fit$fix[npi == p]), logical(1)))
}

# the terms of fform of a fit as keys "bp: sorted:variables" (see termkey)
fformkeys <- function(fit){
  out <- character()
  for (p in 1:5){
    labs <- attr(terms(fit$fform[[p]]), "term.labels")
    if (length(labs) > 0) out <- c(out, termkey(paste0("b", p, ": ", labs)))
  }
  out
}

# the keys of the terms contained in the term with key k (its proper subsets of variables), e.g.
# "b1: A" and "b1: B" for "b1: A:B"; none for a main effect
subterms <- function(k){
  p <- sub(": .*$", "", k)
  v <- strsplit(sub("^b[1-5]: ", "", k), ":", fixed=TRUE)[[1]]
  if (length(v) < 2) return(character())
  unlist(lapply(seq_len(length(v) - 1), function(m) apply(utils::combn(v, m), 2, function(s) paste0(p, ": ", paste(sort(s), collapse=":")))))
}

# the terms of mechanistic (a formula or list of formulas b1 + b2 ~ terms) as keys "bp: sorted:variables",
# with the terms they contain; an error for a term not in fform of its parameter (createmodel adds them
# first, see addmechanistic); with missing=TRUE, the keys of the terms (and those they contain) that are
# not in fform, named by their labels "bp: term"
mechanisticterms <- function(mechanistic, fit, missing=FALSE){
  if (is.null(mechanistic)) return(character())
  if (inherits(mechanistic, "formula")) mechanistic <- list(mechanistic)
  if (!is.list(mechanistic) || !all(vapply(mechanistic, inherits, logical(1), "formula")))
    stop("mechanistic must be a formula or a list of formulas, e.g. list(b1 ~ Genotype).", call.=FALSE)
  out <- character()
  for (f in mechanistic){
    if (length(f) != 3) stop("each formula of mechanistic needs the parameters on the left, e.g. b1 ~ Genotype.", call.=FALSE)
    ps <- all.vars(f[[2]])
    if (length(ps) == 0 || !all(ps %in% paste0("b", 1:5)))
      stop("the left-hand side of a formula of mechanistic must name parameters b1-b5, e.g. b1 + b2 ~ Genotype.", call.=FALSE)
    labs <- attr(terms(stats::as.formula(call("~", f[[3]]))), "term.labels")
    if (length(labs) == 0) next
    fx <- setdiff(ps, paste0("b", estimatedparams(fit)))
    if (length(fx) > 0)
      stop("the parameters ", paste(fx, collapse=", "), " in mechanistic are fixed (or not used by the model) and cannot take covariates.", call.=FALSE)
    for (p in ps){
      have <- attr(terms(fit$fform[[as.integer(sub("b", "", p))]]), "term.labels")
      hk <- termkey(paste0(p, ": ", have))
      for (lab in labs){
        v <- strsplit(lab, ":", fixed=TRUE)[[1]]
        # the term and all the terms it contains
        subs <- unlist(lapply(seq_along(v), function(m) apply(utils::combn(v, m), 2, function(s) termkey(paste0(p, ": ", paste(s, collapse=":"))))))
        if (missing){
          miss <- subs[!subs %in% hk]
          out <- c(out, stats::setNames(miss, miss))
          next
        }
        if (!termkey(paste0(p, ": ", lab)) %in% hk)
          stop("the mechanistic term ", lab, " is not in fform of ", p, ".", call.=FALSE)
        out <- c(out, subs[subs %in% hk])
      }
    }
  }
  if (missing) out[!duplicated(out)] else unique(out)
}

# the fit with the terms of mechanistic that are not in its fform added (with the terms they contain),
# refitted from its estimates, and a warning; the fit itself if all are in fform
addmechanistic <- function(fit, mechanistic, env, progress, verbose){
  miss <- mechanisticterms(mechanistic, fit, missing=TRUE)
  if (length(miss) == 0) return(fit)
  # main effects before the interactions that contain them
  miss <- miss[order(lengths(regmatches(miss, gregexpr(":", miss))))]
  rhs <- fit$fform
  for (k in miss) rhs <- addrhs(rhs, as.integer(substr(k, 2, 2)), sub("^b[1-5]: ", "", k))
  newf <- fformcompact(rhs)
  warning("the mechanistic term", if (length(miss) > 1) "s", " ", paste(miss, collapse=", "), if (length(miss) > 1) " are" else " is",
          " not in the model: the base model is extended to fform = ", newf, " (refitted from its estimates) before the selection.",
          call.=FALSE)
  if (verbose) vmessage("Extending the base model with the mechanistic term", if (length(miss) > 1) "s", " ", paste(miss, collapse=", "), ".")
  f <- refitretry(fit, list(list(fform=fformcall(rhs))), env, progress, what="refit")[[1]]
  if (!inherits(f, "gcTMB"))
    stop("the base model extended with the mechanistic terms (fform = ", newf, ") could not be fitted: ", f, call.=FALSE)
  if (!fitok(f)) warning("the base model extended with the mechanistic terms did not converge; the selection starts from it all the same.", call.=FALSE)
  f
}

# a key of terms named "bp: A:B" that does not depend on the order of the variables: "bp: A:B" sorted
termkey <- function(x){
  vapply(x, function(s){
    p <- sub(": .*$", "", s)
    lab <- sub("^b[1-5]: ", "", s)
    paste0(p, ": ", paste(sort(strsplit(lab, ":", fixed=TRUE)[[1]]), collapse=":"))
  }, character(1), USE.NAMES=FALSE)
}

# the line of print on the relations on parameters without random effects of COSSAC and SAMBA
followtext <- function(x){
  if (length(x$scm) == 0) return(invisible())
  txt <- paste(x$scm, collapse=", ")
  cat(strwrap(if (is.null(x$followup)) paste0("Left out, as on parameters without random effects (followup = \"scm+\" searches them): ", txt)
              else paste0("Searched by ", toupper(x$followup), " afterwards (no random effects): ", txt), exdent=2), sep="\n")
}

#' @rdname createmodel
#' @export
print.gcTMBcreatemodel <- function(x, digits=max(getOption("digits") - 2L, 3L), ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "print"))) return(eval.parent(cl))
  scm <- x$method %in% c("scm", "scm+", "cossac", "samba")
  cmheader(x)
  cat("\nPath:\n")
  p <- x$path
  out <- if (scm) data.frame(Step=p$Step, Term=p$Term, check.names=FALSE) else data.frame(Dropped=p$Dropped, check.names=FALSE)
  out$Df <- ifelse(is.na(p$Df), "", format(p$Df))
  out$LR <- ifelse(is.na(p$LR), "", formatC(p$LR, format="f", digits=3))
  s <- format.pval(p[["Pr(>LR)"]], digits=max(1L, digits - 3L), eps=.Machine$double.eps)
  out[["Pr(>LR)"]] <- ifelse(is.na(p[["Pr(>LR)"]]), "", s)
  out$logLik <- format(p$logLik, digits=digits)
  # the criteria as their change from the model of the step before (negative: the step lowered it),
  # blank on the first row; x$path has the values
  for (nm in c("AIC", "BIC", "BICc")){
    d <- c(NA, diff(p[[nm]]))
    out[[paste0("d", nm)]] <- ifelse(is.na(d), "", formatC(d, format="f", digits=2))
  }
  if (x$method == "samba"){
    # the changes of an iteration are listed below the table, which would be too wide with them
    out$Term[grepl("^iteration", p$Step)] <- ""
    if (all(out$Term == "")) out$Term <- NULL
    for (nm in c("ranef", "variance", "correlation")) out[[nm]] <- p[[nm]]
  }
  print(out, right=TRUE, row.names=FALSE)
  catwrap("dAIC, dBIC, dBICc: the change of the criterion from the step before (negative when the step lowered it); ",
          "x$path has the values.\n")
  if (x$method == "samba" && any(grepl("^iteration", p$Step))){
    cat("\nThe changes of each iteration:\n")
    for (i in which(grepl("^iteration", p$Step)))
      cat(gsub("\001", " ", strwrap(paste0(p$Step[i], ": ", paste(gsub(" ", "\001", strsplit(p$Term[i], ", ", fixed=TRUE)[[1]]), collapse=", ")),
                                    indent=2, exdent=4), fixed=TRUE), sep="\n")
  }
  cat("\nThe model after each step, fform:\n")
  lab <- if (x$method == "samba") ifelse(p$Step == "<start>" | grepl("^iteration", p$Step), p$Step,
                                          paste(ifelse(grepl("backward", p$Step), "-", "+"), p$Term)) else if (scm)
    ifelse(p$Step == "<start>", "<start>", paste(ifelse(grepl("backward", p$Step), "-", "+"), p$Term)) else p$Dropped
  w <- max(nchar(lab))
  for (i in seq_along(lab)) catprefixed(paste0("  ", formatC(lab[i], width=-w), "  "), p$fform[i])
  if (length(x$notes) > 0){
    cat("\nNot considered, as their refit failed or did not converge:\n")
    for (i in seq_along(x$notes)) catprefixed(paste0("  ", names(x$notes)[i], ": "), paste(x$notes[[i]], collapse=", "))
  }
  cmfooter(x)
  invisible(x)
}

# the lines of print and summary of a createmodel result before the path or the history: the method,
# its thresholds or criterion, the candidate relations and the mechanistic terms
cmheader <- function(x){
  scm <- x$method %in% c("scm", "scm+", "cossac", "samba")
  # wrapped between the relations, not within them
  wrap <- function(head, r) cat(gsub("\001", " ", strwrap(paste0(head, paste(gsub(" ", "\001", r), collapse=", ")), exdent=2), fixed=TRUE), sep="\n")
  # a line wrapped to the width of the console
  wcat <- function(...) cat(strwrap(paste0(...), exdent=2), sep="\n")
  if (x$method %in% c("scm", "scm+")){
    wcat("Model building by createmodel(), method = \"", x$method, "\": stepwise covariate modelling",
         if (x$method == "scm+") " (SCM+, with adaptive scope reduction)")
    wcat("Forward inclusion at p < ", x$p.forward, ", backward elimination at p > ", x$p.backward,
         " (likelihood ratio tests)")
    ex <- x$exploratory
    st <- setdiff(x$covariates, ex)
    wrap(paste0("Candidate relations", if (length(ex) > 0) " (structural)", ": "), st)
    if (length(ex) > 0) wrap("Exploratory, searched after them: ", ex)
  } else if (x$method == "cossac"){
    wcat("Model building by createmodel(), method = \"cossac\": COSSAC, stepwise by tests on the random effects")
    wcat("Screening of the relations on ", x$nsamples, " draws of the random effects: forward p < ", x$p.screen[1],
         ", backward p > ", x$p.screen[2])
    wcat(if (x$criterion == "p") paste0("Accepted at likelihood ratio p < ", x$p.forward, " (forward), p > ", x$p.backward, " (backward)")
         else paste0("Accepted if ", x$criterion, " decreases"), "; ", x$runs, " refit", if (x$runs != 1) "s")
    wrap("Candidate relations: ", setdiff(x$covariates, x$scm))
    followtext(x)
  } else if (x$method == "samba"){
    wcat("Model building by createmodel(), method = \"samba\": SAMBA, selection on ", x$nsamples, " draws of the random effects")
    comp <- c(covariates=paste0("covariates (", if (x$criterion == "p") paste0("regression at p < ", x$p.forward, ", refits removed at p > ", x$p.backward)
                                else x$criterion, ")"), ranef="correlations of the random effects", variance="variance function",
              autocorrelation="correlation of the residuals")
    wrap("Selected: ", comp[x$components])
    if (length(setdiff(x$components, "covariates")) > 0) cat("The structures by ", if (x$criterion == "p") "BICc" else x$criterion, "\n", sep="")
    if ("covariates" %in% x$components) wrap("Candidate relations: ", setdiff(x$covariates, x$scm))
    followtext(x)
  } else {
    cat("Model building by createmodel(), method = \"", x$method, "\": backward elimination\n", sep="")
    cat(if (x$criterion == "p") paste0("Dropping the term with the largest likelihood ratio p-value above ", x$p.drop)
        else paste0("Dropping the term whose removal lowers ", x$criterion, " the most"), "\n", sep="")
  }
  if (length(x$mechanistic) > 0){
    m <- if (inherits(x$mechanistic, "formula")) list(x$mechanistic) else x$mechanistic
    cat("Mechanistic terms, never ", if (scm) "removed" else "dropped", ": ", paste(vapply(m, deparse1, character(1)), collapse=", "), "\n", sep="")
  }
  invisible()
}

# the lines of print and summary of a createmodel result after the path or the history: why the search
# stopped and the final model
cmfooter <- function(x){
  scm <- x$method %in% c("scm", "scm+", "cossac", "samba")
  wcat <- function(...) cat(strwrap(paste0(...), exdent=2), sep="\n")
  if (scm){
    cat("\nStopped:\n")
    cat(paste0("  ", names(x$stop), ": ", unlist(x$stop), ".\n"), sep="")
  } else cat("\nStopped: ", x$stop, ".\n", sep="")
  if (x$method %in% c("cossac", "samba")){
    wcat("Identified by ", toupper(x$method), " alone: ", modeltext(x$identified), if (is.null(x$followup)) " (in $fit)", ".")
    if (!is.null(x$followup)) wcat("After ", toupper(x$followup), ": ", modeltext(x$fit), " (in $fit).")
  } else wcat("Final model: fform = ", x$path$fform[nrow(x$path)], " (in $fit).")
  cat(strwrap("Tests and intervals of the final model are optimistic, as its terms were selected on the same data."), sep="\n")
  invisible()
}
