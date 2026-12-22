# =============================================================================
# Protocol_Funnel_CHE.R
# =============================================================================
# Purpose: funnel plot implied by the intercept-only CHE RoBMA model
# (Section 6.2).
#
# The ordinary funnel plot in Section 5.2 shows the data alone. This plot
# overlays the observed estimates on the sampling distribution that the
# fitted RoBMA model predicts, including its adjustment for publication bias.
# Where the observed estimates fall as the predicted funnel says they should,
# the model reproduces the data; where they do not, it has missed part of the
# selection process. It complements the z-plot (Section 6.3), which shows the
# same fit with the standard error collapsed into the z-statistic.
#
# The script loads the fit saved by Protocol_RoBMA_CHE_Intercept.R; it does
# not refit the model.
#
# Output: Figure_Funnel_CHE.png, plus a console count of the estimates that
# fall outside the predicted region (cited in Section 6.2).
# =============================================================================

start_time <- proc.time()   # record start time so run time can be reported

library(here)    # resolves file paths relative to the project root (.Rproj)
library(RoBMA)   # funnel() for fitted RoBMA models; requires RoBMA 5.0.0 or later

# The CHE models were fitted with RoBMA 5.0.0. RoBMA.mv() first appeared in
# 4.1.1, but 5.0 is not backward compatible with it (fits must be redone).
if (packageVersion("RoBMA") < "5.0.0") {
  stop("This script needs RoBMA 5.0.0 or later. ",
       "Run Protocol_Install.R, or see Section 5.4 of the protocol.")
}

fit_rob <- readRDS(here("fit_RoBMA_CHE_intercept.rds"))

# Close any open graphics device first, so the plot goes to the PNG file and
# not to a device left open earlier in the session.
graphics.off()

# metafor also has a funnel() function. RoBMA:: makes sure RoBMA's version,
# which draws the model's predicted funnel, is the one used.
png(here("Figure_Funnel_CHE.png"), width = 2400, height = 1800, res = 360)
RoBMA::funnel(fit_rob, main = "Funnel plot implied by the RoBMA model",
              xlab = "Fisher's z")
dev.off()
cat("Figure saved to Figure_Funnel_CHE.png\n")

# ---- Count the estimates outside the predicted region -----------------------
# The white region is the central 95 percent of the distribution of reported
# estimates that the model predicts. If the model fits, about 2.5 percent of
# the estimates should fall beyond each edge. as_data = TRUE returns the plot
# data instead of drawing the plot: the points (x = effect size, y = standard
# error) and the two edges of the region, each traced at 100 standard errors.
fd <- RoBMA::funnel(fit_rob, as_data = TRUE)
px <- fd$points$x
py <- fd$points$y

# Find both edges of the region at each estimate's standard error, by linear
# interpolation along each edge (rule = 2 extends the end values)
edge1_at <- approx(fd$funnel_edge1$y, fd$funnel_edge1$x, xout = py, rule = 2)$y
edge2_at <- approx(fd$funnel_edge2$y, fd$funnel_edge2$x, xout = py, rule = 2)$y
lower <- pmin(edge1_at, edge2_at)
upper <- pmax(edge1_at, edge2_at)

out_left  <- px < lower
out_right <- px > upper
k <- length(px)
cat(sprintf("\nEstimates outside the predicted 95%% region: %d of %d (%.1f percent)\n",
            sum(out_left | out_right), k, 100 * mean(out_left | out_right)))
cat(sprintf("  beyond the left edge:  %d (about %.0f expected if the model fits)\n",
            sum(out_left), 0.025 * k))
cat(sprintf("  beyond the right edge: %d (about %.0f expected if the model fits)\n",
            sum(out_right), 0.025 * k))

elapsed <- proc.time() - start_time
cat(sprintf("Total run time: %.1f minutes.\n", elapsed["elapsed"] / 60))
