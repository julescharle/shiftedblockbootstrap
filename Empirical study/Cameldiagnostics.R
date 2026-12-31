library(tseries)
library(zoo)
library(forecast)
library(ggplot2)
library(gridExtra)

set.seed(1234)

FILE_PAT <- "^CAMELS_GB_hydromet_timeseries_([0-9]+)_.*\\.csv$"
csvnames <- list.files(pattern = FILE_PAT)

th <- theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank())

roll_plot <- function(x, title, step = 7) {
  df <- data.frame(m = rollapply(x, 30, mean, by = step, align = "center"),
                   s = rollapply(x, 30, sd,   by = step, align = "center"))
  ggplot(df, aes(m, s)) + geom_point(size = 0.3) +
    labs(x = "30 day rolling mean", y = "30 day rolling SD", title = title) + th
}

for (f in sample(csvnames, 6)) {
  d <- read.csv(f)
  rain <- na.omit(d$precipitation)
  flow <- na.omit(d$discharge_vol)
  
  print(adf.test(flow)); print(adf.test(rain))
  for (x in list(rain, flow)) {
    r <- stl(ts(log1p(x), frequency = 365), s.window = "periodic")$time.series[, "remainder"]
    print(Box.test(r^2, lag = 10, type = "Ljung-Box"))
  }
  
  g <- arrangeGrob(ggAcf(rain, lag.max = 720) + labs(title = "Precipitation") + th,
                   ggAcf(flow, lag.max = 720) + labs(title = "River flow") + th,
                   roll_plot(rain, "Precipitation"), roll_plot(flow, "River flow"),
                   ncol = 2)
  ggsave(paste0("diagnostics_", sub(FILE_PAT, "\\1", f), ".eps"), g,
         device = "eps", width = 6.5, height = 5.6, units = "in")
}
