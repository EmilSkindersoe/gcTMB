# FabaHeights25 with a treatment factor, and a soil and genotype made up from the plants (as in
# test-partest.R)
fabatrt <- function(){
  d <- FabaHeights25
  d$trt <- factor(d$Treatment)
  d$soil <- factor(ifelse(d$Plant_ID %% 2 == 0, "Loamy", "Sandy"))
  d$geno <- factor(c("G1", "G2", "G3")[d$Plant_ID %% 3 + 1])
  d
}

# the letters of a partestTMB object with cld=TRUE agree with its p-values: within each family, two
# curves share a letter exactly when their difference is not significant at 1 - level, and "a" goes to
# the largest estimate
expect_cld <- function(p){
  alpha <- 1 - attr(p, "level")
  m <- attr(p, "means")
  expect_true(isTRUE(attr(p, "cld")))
  expect_true("group" %in% names(m))
  by <- attr(p, "by")
  hd <- attr(p, "byheader")
  if (is.null(hd)) hd <- rep("", nrow(p))
  ct <- if (is.null(by)) rownames(p) else substr(rownames(p), nchar(by) + 3, nchar(rownames(p)))
  expect_setequal(unique(hd), unique(m$family))
  for (r in seq_len(nrow(p))){
    cc <- strsplit(ct[r], " - ", fixed=TRUE)[[1]]
    mf <- m[m$family == hd[r], , drop=FALSE]
    g <- mf$group[match(cc, mf$curve)]
    expect_false(anyNA(g))
    share <- length(intersect(strsplit(g[1], "")[[1]], strsplit(g[2], "")[[1]])) > 0
    expect_identical(share, !(p$p.value[r] < alpha), info=rownames(p)[r])
  }
  for (f in unique(m$family)){
    mf <- m[m$family == f, , drop=FALSE]
    expect_true(grepl("a", mf$group[which.max(mf$mean)], fixed=TRUE), info=f)
  }
}

# the pairs that share a letter
cldshare <- function(g){
  s <- strsplit(g, "")
  outer(seq_along(g), seq_along(g), Vectorize(function(i, j) length(intersect(s[[i]], s[[j]])) > 0))
}

test_that("cldletters gives the letters of known patterns, \"a\" to the largest estimate", {
  sig <- function(n, pairs){
    s <- matrix(FALSE, n, n)
    for (p in pairs) s[p[1], p[2]] <- s[p[2], p[1]] <- TRUE
    s
  }
  # a chain: 1 > 2 > 3 > 4, the neighbours do not differ
  expect_identical(gcTMB:::cldletters(sig(4, list(c(1, 3), c(1, 4), c(2, 4))), 4:1), c("a", "ab", "bc", "c"))
  # the same with the estimates in the other order: "a" to the largest, curve 4
  expect_identical(gcTMB:::cldletters(sig(4, list(c(1, 3), c(1, 4), c(2, 4))), 1:4), c("c", "bc", "ab", "a"))
  # nothing significant: one letter; everything significant: a letter each
  expect_identical(gcTMB:::cldletters(sig(3, list()), c(2, 1, 3)), rep("a", 3))
  expect_identical(gcTMB:::cldletters(sig(3, list(c(1, 2), c(1, 3), c(2, 3))), c(2, 1, 3)), c("b", "c", "a"))
  # 1, 2 and 3 differ from each other, 4 from none of them
  l <- gcTMB:::cldletters(sig(4, list(c(1, 2), c(1, 3), c(2, 3))), 4:1)
  expect_identical(l, c("a", "b", "c", "abc"))
  # aligned in columns
  expect_identical(gcTMB:::cldalign(c("a", "ab", "bc", "c")), c("a  ", "ab ", " bc", "  c"))
})

test_that("cldletters represents every pattern of significance, with no more letters than multcompView", {
  set.seed(42)
  for (it in 1:200){
    n <- sample(2:8, 1)
    s <- matrix(FALSE, n, n)
    s[upper.tri(s)] <- runif(n*(n - 1)/2) < runif(1)
    s <- s | t(s)
    est <- rnorm(n)
    l <- gcTMB:::cldletters(s, est)
    # two curves share a letter exactly when they do not differ
    sh <- cldshare(l)
    expect_identical(sh[upper.tri(sh)], !s[upper.tri(s)])
    expect_true(grepl("a", l[which.max(est)], fixed=TRUE))
    if (requireNamespace("multcompView", quietly=TRUE)){
      nm <- paste("c", seq_len(n), sep="")
      pr <- utils::combn(n, 2)
      pv <- setNames(ifelse(s[t(pr)], 0.001, 0.5), paste(nm[pr[1, ]], nm[pr[2, ]], sep="-"))
      ml <- multcompView::multcompLetters(pv, threshold=0.05)$Letters
      msh <- cldshare(unname(ml[nm]))
      expect_identical(msh, sh)
      # the sweep leaves no more letters than multcompView, which keeps some redundant ones
      expect_lte(length(unique(unlist(strsplit(l, "")))), length(unique(unlist(strsplit(ml, "")))))
    }
  }
})

test_that("cldletters agrees with multcompView::multcompLetters", {
  skip_if_not_installed("multcompView")
  s <- matrix(FALSE, 5, 5)
  dimnames(s) <- list(LETTERS[1:5], LETTERS[1:5])
  for (p in list(c(1, 4), c(1, 5), c(2, 5), c(3, 5))) s[p[1], p[2]] <- s[p[2], p[1]] <- TRUE
  l <- gcTMB:::cldletters(s, 5:1)
  ml <- multcompView::multcompLetters(s)$Letters
  expect_identical(cldshare(l), cldshare(unname(ml)))
  expect_identical(l, c("a", "ab", "ab", "bc", "c"))
})

test_that("partest with cld gives letters within each family, from the p-values of all the pairs", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=d)
  p <- partest(f, parm="b1", cld=TRUE)
  # all the pairs, by Tukey's method, the same comparisons as contrasts = "tukey"
  pt <- partest(f, parm="b1", contrasts="tukey")
  expect_equal(as.data.frame(p), as.data.frame(pt), ignore_attr=c("means", "cld"))
  expect_identical(attr(p, "contrasts"), "tukey")
  expect_cld(p)
  m <- attr(p, "means")
  expect_equal(m$curve, paste("trt=", levels(d$trt), sep=""))
  # the estimates of the curves: the parameters of the population curves, with their standard errors
  cf <- coef(f)
  expect_equal(m$mean[1], unname(cf["b1:(Intercept)"]))
  expect_equal(m$SE[1], unname(sqrt(vcov(f)["b1:(Intercept)", "b1:(Intercept)"])))
  out <- capture.output(print(p))
  expect_match(out[1], "^Estimates of b1 \\(asymptote\\), with a compact letter display")
  # the notes are wrapped to the width of the console: matched in the joined lines
  expect_true(grepl("Curves sharing a letter do not differ significantly at the 0.05 level \\(single-step \\(Tukey\\) method for 10 comparisons\\)", paste(out, collapse=" ")))
  expect_true(which(grepl("^Estimates", out)) < which(grepl("^Pairwise differences", out)))
  # the level of the letters is 1 - level
  p90 <- partest(f, parm="b1", cld=TRUE, level=0.9)
  expect_cld(p90)
  expect_true(grepl("at the 0.1 level", paste(capture.output(print(p90)), collapse=" ")))
  # unadjusted and holm: letters from the p-values of the table, with a note when unadjusted
  pn <- partest(f, parm="b1", cld=TRUE, adjust="none")
  expect_cld(pn)
  expect_true(grepl("unadjusted p-values", paste(capture.output(print(pn)), collapse=" ")))
  ph <- partest(f, parm="b1", cld=TRUE, adjust="holm")
  expect_cld(ph)
  expect_true(grepl("holm method for 10 comparisons", paste(capture.output(print(ph)), collapse=" ")))
  # the other contrasts are an error, given explicitly
  expect_error(partest(f, parm="b1", contrasts="dunnett", cld=TRUE), "needs the comparisons of all the pairs")
  expect_error(partest(f, parm="b1", contrasts="rest", cld=TRUE), "needs the comparisons of all the pairs")
  expect_error(partest(f, parm="b1", cld=NA), "cld must be TRUE or FALSE")
  # without cld, as before: no means and no letters
  expect_null(attr(pt, "means"))
  # the log link: the means also on the original scale
  fl <- gcTMB(Height ~ DAS, fform=b1 ~ trt, data=d, link=c(b1="log"))
  pl <- partest(fl, parm="b1", cld=TRUE)
  expect_cld(pl)
  expect_equal(attr(pl, "means")$exp.mean, exp(attr(pl, "means")$mean))
})

test_that("partest with cld makes the letters within the groups of by and for each parameter", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ geno * soil, data=d)
  p <- partest(f, parm="b1", by="soil", cld=TRUE, adjust="none")
  expect_cld(p)
  m <- attr(p, "means")
  expect_identical(unique(m$family), c("soil = Loamy", "soil = Sandy"))
  expect_equal(m$curve, rep(paste("geno=", levels(d$geno), sep=""), 2))
  # the same letters as the curves of each group alone
  loamy <- partest(f, newdata=data.frame(geno=levels(d$geno), soil="Loamy"), parm="b1", cld=TRUE, adjust="none")
  expect_identical(m$group[1:3], attr(loamy, "means")$group)
  expect_true(any(grepl("3 comparisons per group", capture.output(print(p)))))
  # several parameters, each a family of its own
  p2 <- partest(f, parm=c("b1", "b2"), by="soil", cld=TRUE)
  expect_cld(p2)
  expect_identical(unique(attr(p2, "means")$family),
                   c("b1 (asymptote), soil = Loamy", "b1 (asymptote), soil = Sandy",
                     "b2 (location in time), soil = Loamy", "b2 (location in time), soil = Sandy"))
  p3 <- partest(f, parm=c("b1", "b2"), cld=TRUE)
  expect_cld(p3)
  expect_identical(unique(attr(p3, "means")$family), c("b1 (asymptote)", "b2 (location in time)"))
  # with average: the marginal means, with their letters
  pa <- partest(f, parm="b1", average="soil", cld=TRUE)
  expect_cld(pa)
  expect_equal(attr(pa, "means")$curve, paste("geno=", levels(d$geno), sep=""))
  expect_match(paste(capture.output(print(pa)), collapse=" "), "^Marginal means of b1 \\(asymptote\\), averaged over soil with equal weights, with a compact letter display")
  # summary() gives the letters of the curves compared, those of the means, and both list the curves
  # from the largest estimate to the smallest, so that "a" comes first, as cld() of multcomp
  m <- attr(pa, "means")
  ms <- m[order(-m$mean), ]
  sa <- summary(pa)
  expect_equal(sa$curves$curve, ms$curve)
  expect_equal(sa$curves$group, ms$group)
  expect_false(is.unsorted(rev(sa$curves$estimate)))
  out <- capture.output(print(sa))
  i <- grep("^Curves compared", out)
  expect_match(out[i + 1], "group$")
  rows <- out[i + 1 + seq_len(nrow(sa$curves))]
  expect_true(all(endsWith(rows, cldalign(ms$group))))
  expect_true(all(startsWith(rows, ms$curve)))
  expect_match(rows[1], "a *$")
  po <- capture.output(print(pa))
  expect_equal(match(ms$curve, sub("^ *([^ ]+) .*", "\\1", po)), sort(match(ms$curve, sub("^ *([^ ]+) .*", "\\1", po))))
  # without cld, no letters
  expect_null(summary(partest(f, parm="b1", average="soil", contrasts="tukey"))$curves$group)
})

test_that("partest with cld on timeto, maxrate and auc gives letters within each level, quantity and interval", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=d)
  pt <- partest(timeto(f, level=c(50, 90)), cld=TRUE)
  expect_cld(pt)
  expect_identical(unique(attr(pt, "means")$family), c("level = 50%", "level = 90%"))
  expect_error(partest(timeto(f), contrasts="dunnett", cld=TRUE), "needs the comparisons of all the pairs")
  pm <- partest(maxrate(f), cld=TRUE, adjust="none")
  expect_cld(pm)
  expect_identical(unique(attr(pm, "means")$family), c("quantity = tmax", "quantity = rate", "quantity = fraction"))
  # ratio: the means on the log scale, also on the original scale
  pr <- partest(maxrate(f), parm="rate", cld=TRUE, ratio=TRUE)
  expect_cld(pr)
  mr <- attr(pr, "means")
  r <- coef(maxrate(f))[grep("^rate:", names(coef(maxrate(f))))]
  expect_equal(mr$exp.mean, unname(r))
  expect_equal(mr$mean, log(unname(r)))
  pa <- partest(auc(f, from=c(0, 20), to=c(84, 60)), cld=TRUE)
  expect_cld(pa)
  expect_identical(unique(attr(pa, "means")$family), c("interval = [0,84]", "interval = [20,60]"))
  # by: within the groups of each interval
  f2 <- gcTMB(Height ~ DAS, fform=b1 ~ trt + soil, data=d)
  pb <- partest(auc(f2), by="soil", cld=TRUE, adjust="none")
  expect_cld(pb)
  expect_equal(length(unique(attr(pb, "means")$family)), 2)
})

test_that("toLatex of partest with cld has the means with their letters", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=b1 ~ trt, data=d)
  p <- partest(f, parm="b1", cld=TRUE)
  tl <- toLatex(p)
  expect_true(any(grepl("^Curve & Mean & SE & Lower & Upper & Group \\\\\\\\$", tl)))
  expect_true(any(grepl("\\texttt{a", tl, fixed=TRUE)))
  expect_true(any(grepl("Curves sharing a letter do not differ significantly", tl)))
  expect_equal(sum(tl == "\\begin{tabular}{lrrrrr}"), 1)
  # without the means
  expect_false(any(grepl("Group", toLatex(p, means=FALSE))))
  # print(latex = TRUE) passes means on
  expect_true(any(grepl("Group", capture.output(print(p, latex=TRUE)))))
  # the marginal means of average are left out by default, and given with means = TRUE
  pa <- partest(gcTMB(Height ~ DAS, fform=b1 ~ trt + soil, data=d), parm="b1", average="soil")
  expect_false(any(grepl("^Curve", toLatex(pa))))
  expect_true(any(grepl("^Curve & Mean", toLatex(pa, means=TRUE))))
})
