# Penstemon Plant Experiment
# BIOS 15
# Riley Stephen
# December 13th, 2026

# The following script was built to fit collected data from penstemon-2.txt to 
# a regression model. Using primarily a linear regression model as well 
# as a general linear mixed model to test the random effects. The models were
# fit to the data. Different tests such as AIC and R2 were used on the data 
# to see the statistical significance of different predictors and models

library(ggplot2) # For plotting
library(patchwork) # For combining ggplots together
library(glmmTMB) # For GLMM model
library(stargazer) # Building nice tables
library(MuMIn) # For R2
library(ggeffects) # For ggpredict

dat = read.delim("penstemon-2.txt")

# Log transform scent data with log(x+1) to account for any zeros in 
# scent data as well as outliers. 
dat$log_tscent = log(dat$tscent + 1)

# Scale all data [(value - mean) / SD]. This standardizes all the morphological
# data so it can be interpreted on the same scale in the results.
dat$height_scaled = as.numeric(scale(dat$height))
dat$flwsize_scaled = as.numeric(scale(dat$flwsize))
dat$inflorlen_scaled = as.numeric(scale(dat$InflorLen)) 
dat$flowers_scaled = as.numeric(scale(dat$flowers))

# Function that generates plots for fitness plotted against all variables in penstemon-2.txt
raw_plots = function(var, xlab) {
  ggplot() +
    geom_point(data = dat, aes(x = .data[[var]] , y = fitness),
               alpha = 0.4, color = "purple") +
    labs(x = xlab, y = "Fitness") +
    theme_classic()
}

pop_rawplot = raw_plots("Pop", "Penstemon Population")
block_rawplot = raw_plots("Block", "Community Garden Block Number")
flwsize_rawplot = raw_plots("flwsize", "Flower Size (mm)")
flwdate_rawplot = raw_plots("FlwDate", "Flowering Date Since Jan 1 (days)")
height_rawplot = raw_plots("height", "Plant Height (cm)")
inflorlen_rawplot = raw_plots("InflorLen", "Inflorescence Length (cm)")
flowers_rawplot = raw_plots("flowers", "Number of Flowers")
aborted_rawplot = raw_plots("aborted", "Number of Aborted Flowers")
fruits_rawplot = raw_plots("fruits", "Number of Fruits")
openflws_rawplot = raw_plots("openflws", "Number of Simultaneous Open Flowers")
tscent_rawplot = raw_plots("tscent", "Total Scent Emission (ng/L/h)")
log_tscent_rawplot = raw_plots("log_tscent", "Total Scent Emission (log(ng/L/h))")

flwsize_rawplot + flwdate_rawplot
(flowers_rawplot + aborted_rawplot) / (fruits_rawplot + height_rawplot)
inflorlen_rawplot
pop_rawplot + block_rawplot
openflws_rawplot
tscent_rawplot + log_tscent_rawplot

# Model 1: Log transformed scent only.
m1 = lm(fitness ~ log_tscent, 
                data = dat)

# Model 2: Log transformed scent with all physical traits scaled and population.
# R2 Test
m2 = lm(fitness ~ log_tscent + height_scaled + flwsize_scaled + 
               inflorlen_scaled + Pop + flowers_scaled,
             data = dat)

r.squaredGLMM(m2)

# Model 3: Physical traits scaled and population.
# R2 Test
m3 = lm(fitness ~ height_scaled + flwsize_scaled + inflorlen_scaled + 
               Pop + flowers_scaled, 
             data = dat)

r.squaredGLMM(m3)

# Model 3b: Physical traits scaled and population along with random effect "block".
m3_block = glmmTMB(fitness ~ height_scaled + flwsize_scaled + inflorlen_scaled + 
               Pop + flowers_scaled + (1|Block), 
             family = "gaussian", 
             data = dat)

# Testing if random effect has any statistical significance on fitness variation.
AIC(m3, m3_block)
VarCorr(m3_block)

# Model 4: Physical traits scaled, no flower count, and population.
# R2 Test
m4 = lm(fitness ~ height_scaled + flwsize_scaled + inflorlen_scaled + Pop, 
                  data = dat)

r.squaredGLMM(m4)

# AIC test to compare models and summary table of best model (m3).
AIC_table = as.data.frame(AIC(m4, m3, m2))
rownames(AIC_table) = c("Without Flower Count and Scent",   
                    "Without Scent",                     
                    "With Scent")

# Making the tables paper ready.
stargazer(AIC_table, type = "text")
stargazer(AIC_table, type = "html",
          summary = FALSE,
          title = "Table 1: Model AIC comparing models with and without scent included as well as the impact of flower count on the variance of fitness.", 
          digits = 2,
          out = "AIC_Comparison.html")

stargazer(m3, type = "text")
stargazer(m3, type = "html",
          dep.var.labels = "Fitness",
          covariate.labels = c("Plant height",
                               "Flower size",
                               "Inflorescence length",
                               "Population TH",
                               "Population WF",
                               "Flower count",
                               "Intercept"),
          star.cutoffs = c(0.05, 0.01, 0.001),
          notes = "*p<0.05; **p<0.01; ***p<0.001", 
          notes.append = FALSE,
          digits = 2,
          title = "Table 2: Best Model (Without Scent). Physical Traits were standardized (Per 1 SD). Population effects relative to NR.",
          out = "FinalModelSummary.html")

# Unique colors to see populations on plots.
population_colors = c("#386CB0", "#7FC97F", "#BEAED4")
names(population_colors) = levels(dat$Pop)

# Function which plots the model predicted fitness from the predictors.
# Returns values back to original state, not standardized.
# Builds plots for each predictor that needed to be plotted. 
plot_results = function(scaled, predictor, x_label, title) {
  est_pred = ggpredict(m3, terms = paste0(scaled, " [all]"))
  est_pred$x_raw = est_pred$x * sd(dat[[predictor]]) + mean(dat[[predictor]])
  
  ggplot() +
    geom_ribbon(data = est_pred, aes(x = x_raw, ymin = conf.low, ymax = conf.high),
                fill = "grey80", alpha = 0.6) + 
    geom_point(data = dat, aes(x = .data[[predictor]], y = fitness, colour = Pop), 
               alpha = 0.8, size = 2) + 
    geom_line(data = est_pred, aes(x = x_raw, y = predicted)) + 
    scale_colour_manual(values = population_colors, name = "Population") +
    coord_cartesian(ylim = range(dat$fitness)) +
    labs(title = title, x = x_label, y = "Fitness") +
    theme_classic()
}

results_flowers = plot_results("flowers_scaled", "flowers", "Flower Count", "1A")
results_flwsize = plot_results("flwsize_scaled", "flwsize", "Flower Size (mm)", "1C")
results_height =plot_results("height_scaled", "height", "Plant Height (cm)", "1B")
results_inflorlen = plot_results("inflorlen_scaled", "InflorLen", "Inflorescence Length (cm)", "1D")

# Resulting Plots.
results_flwsize
results_height
results_flowers
results_inflorlen
