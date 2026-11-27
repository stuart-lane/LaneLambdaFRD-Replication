# =============================================================================
# Empirical application: effect of ART initiation within six months on
# retention in HIV care at 18-24 months (Bor et al., 2017 data).
#
# Produces the main table (estimates, first-stage diagnostics, AR set) and the
# bandwidth-sensitivity figure.
#
# =============================================================================

library(foreign)
library(rdrobust)
library(RDHonest)
library(LambdaFRD)

source("ART_AR.R")


# ---- Settings ---------------------------------------------------------------

DATA_FILE  <- "ART.dta"
OUT_DIR    <- "output"
LEGEND_TEX <- "ART_bandwidth_latex_SRD.tex"  # LaTeX wrapper adding the legend

OUTCOME    <- "test_18_24"  # retention in care at 18-24 months
TREATMENT  <- "art_6m"      # ART initiation within six months
RUNNING    <- "cd4"         # first CD4 count
CUTOFF     <- 350

bw_rules   <- c("mserd", "cerrd")  # rdrobust bandwidth selectors for the table
bw_grid    <- seq(40, 150, 5)      # bandwidth grid for the figure
ar_grid_n  <- 801L                 # grid size for Anderson-Rubin set inversion


# ---- Data -------------------------------------------------------------------

d <- read.dta(DATA_FILE)
d <- d[complete.cases(d[, c(OUTCOME, TREATMENT, RUNNING)]), ]

# x >= 0 is the ineligible side (CD4 >= 350); eligibility is CD4 < 350.
x <- d[[RUNNING]] - CUTOFF
y <- d[[OUTCOME]]
D <- d[[TREATMENT]]


# ---- Data-driven bandwidths -------------------------------------------------

base <- data.frame(rule = bw_rules, h = NA_real_)
for (i in seq_along(bw_rules)) {
  bws <- rdrobust(y, x, fuzzy = D, bwselect = bw_rules[i], masspoints = "adjust")$bws
  base$h[i] <- as.numeric(bws[1, 1])
}

h0 <- 123.00702
a <- rdrobust(y, x, fuzzy = D, h = h0, b = h0, masspoints = "off")
b <- rdrobust(y, x, fuzzy = D, h = h0, b = h0, masspoints = "adjust")
cbind(off = c(a$coef, a$se), adjust = c(b$coef, b$se))


# ---- Estimators at a given bandwidth (h = b) --------------------------------

est_row <- function(h, method, estimate, lower, upper, lambda = NA_real_) {
  data.frame(h, b = h, method, lambda, estimate, lower, upper,
             length = upper - lower)
}

fit <- function(h) {
  rd <- rdrobust(y, x, fuzzy = D, h = h, b = h)
  
  lambda_fit <- function(target) {
    LambdaFRD(y, x, fuzzy  = D,
              h            = h,
              b            = h,
              alpha_rule   = "trace",
              psi          = 1,
              trace_weight = "kernel",
              trace_target = target,
              vce          = "nn")
  }
  f_un <- lambda_fit("uncorrected")  # lambda* (uncorrected ratio-bias target)
  f_bc <- lambda_fit("bc")           # lambda*_BC (bias-corrected target)
  
  rbind(
    est_row(h, "FRD conventional",
            rd$coef[1], rd$ci[1, 1], rd$ci[1, 2]),
    est_row(h, "FRD BC",
            rd$coef[2], rd$ci[3, 1], rd$ci[3, 2]),
    est_row(h, "Lambda unBC",
            f_un$tau_lambda, f_un$ci_lower_conv, f_un$ci_upper_conv, f_un$lambda),
    est_row(h, "Lambda BC (uncorrected target)",
            f_un$tau_BC, f_un$ci_lower_BC, f_un$ci_upper_BC, f_un$lambda),
    est_row(h, "Lambda BC (BC target)",
            f_bc$tau_BC, f_bc$ci_lower_BC, f_bc$ci_upper_BC, f_bc$lambda)
  )
}

# Grid for the figure, plus the exact selected bandwidths for the table.
grid <- sort(unique(c(bw_grid, base$h)))
r    <- do.call(rbind, lapply(grid, fit))


# ---- First-stage and OLS (SRD, lambda = 0) diagnostics ----------------------

diagnostics_at <- function(h) {
  ii <- abs(x) < h
  u  <- x[ii] / h
  Z  <- as.numeric(u >= 0)
  w  <- 1 - abs(u)  # triangular kernel weights
  
  # Sharp RD on the TREATMENT; sign flipped so the jump is eligible minus ineligible.
  f1 <- rdrobust(D, x, h = h, b = h)
  first_stage <- data.frame(h,
                            n    = sum(ii),
                            jump = -f1$coef[1],
                            F_NN = (f1$coef[1] / f1$se[1])^2)
  
  # Weighted OLS of Y on D with side-specific linear trends (the lambda = 0 estimator).
  V   <- cbind(1, (1 - Z) * u, Z * u, D[ii])
  ols <- data.frame(h, OLS_structural = unname(lm.wfit(V, y[ii], w)$coefficients[4]))
  
  list(first_stage = first_stage, ols = ols)
}

dg <- lapply(grid, diagnostics_at)
fs <- do.call(rbind, lapply(dg, `[[`, "first_stage"))
o  <- do.call(rbind, lapply(dg, `[[`, "ols"))


# ---- Main table -------------------------------------------------------------

tab <- do.call(rbind, lapply(seq_along(bw_rules), function(i) {
  data.frame(rule = base$rule[i], r[r$h == base$h[i], ])
}))
diagnostics <- merge(base, fs, by = "h", sort = FALSE)

# Bias-aware AR set: default quartic ROT smoothness bound, own FLCI bandwidth.
centre <- tab$estimate[tab$rule == "mserd" & tab$method == "FRD conventional"]
ar <- invert_AR(data.frame(Y = y, D = D, X = x), centre,
                grid_n = ar_grid_n, fast_certified = TRUE)
ar_out <- data.frame(h  = ar$diagnostics$h,
                     n  = ar$diagnostics$n,
                     ar$set,
                     all_real_certified = ar$diagnostics$all_real_certified)

print(tab)

# ---- Save results -----------------------------------------------------------

dir.create(OUT_DIR, showWarnings = FALSE)

save_csv <- function(df, name) {
  write.csv(df, file.path(OUT_DIR, name), row.names = FALSE)
}
save_csv(tab,         "main_table_estimates.csv")
save_csv(diagnostics, "main_table_diagnostics.csv")
save_csv(ar_out,      "main_table_AR.csv")
save_csv(r,           "figure_estimates.csv")
save_csv(fs,          "figure_first_stage.csv")
save_csv(o,           "figure_SRD.csv")

cat("\nMAIN TABLE\n")
print(tab,         digits = 6, row.names = FALSE)
print(diagnostics, digits = 6, row.names = FALSE)
print(ar$set)


# ---- Figure -----------------------------------------------------------------

plot_bc <- function(r, fs, o, base) {
  par(mar = c(4, 4, 1, 1), mgp = c(2.4, 0.65, 0), cex = 0.95)
  plot(c(40, 150), c(-2, 6), xaxs = "i", yaxs = "i", type = "n",
       xlab = "Bandwidth (CD4 cells per microlitre)",
       ylab = "Retention effect")
  
  # Bias-corrected estimators: shaded CI band, dashed limits, solid estimate.
  bc_methods <- c("FRD BC", "Lambda BC (uncorrected target)", "Lambda BC (BC target)")
  bc_cols    <- c("#333333", "#D55E00", "#0072B2")
  for (j in seq_along(bc_methods)) {
    z <- r[r$method == bc_methods[j], ]
    polygon(c(z$h, rev(z$h)), c(z$lower, rev(z$upper)),
            col = adjustcolor(bc_cols[j], 0.08), border = NA)
    lines(z$h, z$lower,    col = bc_cols[j], lty = 2, lwd = 0.65)
    lines(z$h, z$upper,    col = bc_cols[j], lty = 2, lwd = 0.65)
    lines(z$h, z$estimate, col = bc_cols[j], lwd = 1.8)
  }
  
  # Uncorrected estimators: dotted limits, dashed estimate.
  un_methods <- c("FRD conventional", "Lambda unBC")
  un_cols    <- c("#333333", "#0072B2")
  for (j in seq_along(un_methods)) {
    z <- r[r$method == un_methods[j], ]
    lines(z$h, z$lower,    col = un_cols[j], lty = 3, lwd = 0.7)
    lines(z$h, z$upper,    col = un_cols[j], lty = 3, lwd = 0.7)
    lines(z$h, z$estimate, col = un_cols[j], lty = 2, lwd = 1.5)
  }
  
  lines(o$h,  o$OLS_structural, col = "#009E73", lty = 2, lwd = 2)    # SRD (lambda = 0)
  lines(fs$h, fs$F_NN,          col = "#AA4499", lty = 4, lwd = 1.8)  # first-stage F
  
  abline(h = 0, lty = 3, col = "grey40")
  abline(v = base$h[base$rule == "mserd"], lty = 2, col = "grey60")
  abline(v = base$h[base$rule == "cerrd"], lty = 4, col = "grey60")
}

cairo_pdf(file.path(OUT_DIR, "ART_bandwidth_no_legend.pdf"),
          width = 6.8, height = 4.1, pointsize = 10, family = "Times New Roman")
plot_bc(r, fs, o, base)
invisible(dev.off())


# ---- Legend: LaTeX wrapper around the base PDF ------------------------------
# Written here so the figure does not depend on a separate .tex file.

legend_src <- r"---(\documentclass{article}
\usepackage[paperwidth=6.8in,paperheight=4.1in,margin=0in]{geometry}
\usepackage{graphicx,xcolor}
\pagestyle{empty}
\setlength{\parindent}{0pt}
\setlength{\unitlength}{1in}
\definecolor{frd}{HTML}{333333}
\definecolor{unc}{HTML}{D55E00}
\definecolor{bc}{HTML}{0072B2}
\definecolor{ols}{HTML}{009E73}
\definecolor{fs}{HTML}{AA4499}
\newcommand{\BC}{\mathrm{BC}}
\newcommand{\solid}[1]{{\color{#1}\rule[2pt]{19pt}{1pt}}}
\newcommand{\dashed}[1]{{\color{#1}\rule[2pt]{5pt}{1pt}\kern2pt\rule[2pt]{5pt}{1pt}\kern2pt\rule[2pt]{5pt}{1pt}}}
\newcommand{\dotdash}[1]{{\color{#1}\rule[2pt]{1pt}{1pt}\kern3pt\rule[2pt]{7pt}{1pt}\kern3pt\rule[2pt]{1pt}{1pt}}}
\begin{document}%
\noindent\begin{picture}(6.8,4.1)(0,0)
\put(0,0){\includegraphics[width=6.8in,height=4.1in]{ART_bandwidth_no_legend.pdf}}
\put(5.45,3.88){\makebox(0,0)[tl]{\fontsize{9}{11}\selectfont
\renewcommand{\arraystretch}{1.15}%
\begin{tabular}{@{}l@{\hspace{6pt}}l@{}}
\dashed{frd} & $\hat{\tau}_1$\\[1pt]
\dashed{bc} & $\hat{\tau}_{\lambda^*}$\\[1pt]
\solid{frd} & $\hat{\tau}_1^{\BC}$\\[1pt]
\solid{unc} & $\hat{\tau}_{\lambda^*}^{\BC}$\\[1pt]
\solid{bc} & $\hat{\tau}_{\lambda^*_{\BC}}^{\BC}$\\[1pt]
\dashed{ols} & $\hat{\tau}_{\mathrm{SRD}}$\\[1pt]
\dotdash{fs} & $F$
\end{tabular}}}
\end{picture}%
\end{document})---"
writeLines(legend_src, file.path(OUT_DIR, LEGEND_TEX))

# Compile the wrapper in the output folder to add the legend.
local({
  old_wd <- setwd(OUT_DIR)
  on.exit(setwd(old_wd))
  
  latex <- Sys.which("pdflatex")
  if (!nzchar(latex)) {
    stop("Numeric results and base PDF saved. Install a TeX distribution, then run ",
         "pdflatex ", LEGEND_TEX, " in '", OUT_DIR, "' for the final figure.")
  }
  
  status <- system2(latex,
                    c("-interaction=nonstopmode", "-halt-on-error", LEGEND_TEX),
                    stdout = "latex_build.log", stderr = "latex_build.log")
  if (status != 0L) stop("LaTeX compilation failed; see ", OUT_DIR, "/latex_build.log.")
})

capture.output(sessionInfo(), file = file.path(OUT_DIR, "sessionInfo.txt"))
cat(sprintf("\nCreated %s/main_table_*.csv and %s/%s.\n",
            OUT_DIR, OUT_DIR, sub("\\.tex$", ".pdf", LEGEND_TEX)))