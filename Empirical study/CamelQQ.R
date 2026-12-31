library(lmtest)
library(vars)
library(forecast)
library(sandwich)

COLS <- c(2, 6); DATE_COL <- 1; K_HARM <- 2
FILE_PAT  <- "^CAMELS_GB_hydromet_timeseries_([0-9]+)_.*\\.csv$"
csvnames  <- list.files(pattern = FILE_PAT)
gauge_ids <- as.numeric(sub(FILE_PAT, "\\1", csvnames))
lag_matrix <- cbind(id = gauge_ids, lag = NA_real_)

for (i in seq_along(csvnames)) {
  d  <- na.omit(read.csv(csvnames[i])[, c(DATE_COL, COLS)])
  tt <- as.numeric(as.Date(d[[1]]))
  H  <- do.call(cbind, lapply(1:K_HARM, function(k)
    cbind(sin(2 * pi * k * tt / 365.25), cos(2 * pi * k * tt / 365.25))))
  XY <- cbind(X = residuals(lm(d[[2]] ~ H)), Y = residuals(lm(d[[3]] ~ H)))
  lag_matrix[i, 2] <- VARselect(XY, lag.max = 20, type = "const")$selection[1]
}

table(lag_matrix[, 2])

p <- ggplot(data.frame(value = lag_matrix[, 2]), aes(x = value)) +
  geom_histogram(fill = "grey80", colour = "black", bins = 15) +
  labs(x = "Value", y = "Frequency") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank())

ggsave("aic.eps", p, device = "eps",
       width = 4, height = 6, units = "in")


library(data.table)
vals <- list(Precipitation = samp$rainfall, `River flow` = samp$flow,
             `log(Precipitation)` = log1p(samp$rainfall), `log(River flow)` = log1p(samp$flow))
pr <- ppoints(1000)

qd <- do.call(rbind, lapply(names(vals), function(v) {
  q <- quantile(vals[[v]], c(.25, .75), na.rm = TRUE, names = FALSE)
  s <- diff(q) / diff(qnorm(c(.25, .75)))
  data.frame(var = v, theo = qnorm(pr),
             samp = quantile(vals[[v]], pr, na.rm = TRUE, names = FALSE),
             slope = s, int = q[1] - s * qnorm(.25))
}))
qd$var <- factor(qd$var, levels = names(vals))

p_qq <- ggplot(qd, aes(theo, samp)) +
  geom_abline(data = unique(qd[c("var", "slope", "int")]),
              aes(slope = slope, intercept = int),
              linetype = "dashed", colour = "grey40") +
  geom_line() +
  facet_wrap(~ var, ncol = 2, scales = "free") +
  labs(x = "Normal quantile", y = "Sample quantile") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_blank())
p_qq
ggsave("camelsqq.eps", p_qq, device = "eps", width = 6.5, height = 5.6, units = "in")
