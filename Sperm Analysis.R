# SPERM ANALYSIS 

library(ggplot2) 
library(janitor) 
library(tidyverse) 

# loading data into R
manualCASA <- read.csv("ManualCASA.csv")
manualCASA
expert <- read.csv("expert.csv")
expert

# identify measurement columns
columns <- c("Manual_1", "Manual_2",
             "CASA_1", "CASA_2")
columns

# assigning each student an ID 
manualCASA$Student <- factor(seq_len(nrow(manualCASA)))
manualCASA$Student 

# measures of central tendency and dispersion STUDENT DATASET 
studentmean = sapply(manualCASA[columns], mean, na.rm = TRUE )
studentmean
studentmedian = sapply(manualCASA[columns], median, na.rm = TRUE )
studentmedian
studentSD = sapply(manualCASA[columns], sd , na.rm = TRUE )
studentSD
studentIQR = sapply(manualCASA[columns], IQR , na.rm = TRUE )
studentIQR
#coefficient of variation (as a decimal) - accounts for inter-student variability 
studentCV = studentSD/studentmean
studentCV 

# measures of central tendency and dispersion EXPERT 
expertmean = sapply(expert[columns], mean, na.rm = TRUE )
expertmean
expertmedian = sapply(expert[columns], median, na.rm = TRUE )
expertmedian
expertSD = sapply(expert[columns], sd, na.rm = TRUE )
expertSD
expertIQR = sapply(expert[columns], IQR , na.rm = TRUE )
expertIQR
expertCV = expertSD/expertmean
expertCV

# reshaping data to be in correct format for anova analysis 
studentlong <- reshape(
  manualCASA,
  varying = columns,
  v.names = "SpermCount",
  timevar = "Condition",
  times = columns,
  idvar = "Student",
  direction = "long")

studentlong$Method <- factor(
  sub("_.*", "", studentlong$Condition),
  levels = c("Manual", "CASA"))

studentlong$Sample <- factor(
  sub(".*_", "", studentlong$Condition))

head(studentlong)

expertlong <- reshape(
  expert,
  varying = columns,
  v.names = "SpermCount",
  timevar = "Condition",
  times = columns,
  idvar = "Expert",
  direction = "long")

expertlong$Method <- factor(
  sub("_.*", "", expertlong$Condition),
  levels = c("Manual", "CASA"))

expertlong$Sample <- factor(
  sub(".*_", "", expertlong$Condition))

head(expertlong)


# boxplots 
studentboxplot <- ggplot(studentlong, aes(x = Method, y = SpermCount, fill = Method)) +
  stat_boxplot(geom = "errorbar",
                     width = 0.2)+
  geom_boxplot(width = 0.5,
                 alpha = 0.6,
                 outlier.shape = NA) +
  geom_jitter(width = 0.12,
                size = 2, 
                alpha = 0.6) +
  facet_wrap(~Sample, labeller = label_both)+
  labs(x = "Counting method",
       y = expression(Sperm~concentration~"("*times~10^6~mL^{-1}*")"))+
  theme_classic() +
  theme(legend.position = "none")
studentboxplot

# removing outlier for Manual Sample 2 
boxplot.stats(manualCASA$Manual_2)$out
which.max(manualCASA$Manual_2)
manualCASA_clean <- manualCASA
manualCASA_clean$Manual_2[which.max(manualCASA$Manual_2)] <- NA
manualCASA_clean

#reshaping data again 
cleanstudentlong <- reshape(
  manualCASA_clean,
  varying = columns,
  v.names = "SpermCount",
  timevar = "Condition",
  times = columns,
  idvar = "Student",
  direction = "long")

cleanstudentlong$Method <- factor(
  sub("_.*", "", cleanstudentlong$Condition),
  levels = c("Manual", "CASA"))

cleanstudentlong$Sample <- factor(
  sub(".*_", "", cleanstudentlong$Condition))

head(cleanstudentlong)

# boxplots - cleaned data 
cleanstudentboxplot <- ggplot(cleanstudentlong, aes(x = Method, y = SpermCount, fill = Method)) +
  stat_boxplot(geom = "errorbar",
               width = 0.2)+
  geom_boxplot(width = 0.5,
               alpha = 0.6,
               outlier.shape = NA) +
  geom_jitter(width = 0.2,
              size = 1, 
              alpha = 0.6) +
  facet_wrap(~Sample, labeller = label_both)+
  labs(x = "Counting method",
       y = expression(Sperm~concentration~"("*times~10^6~mL^{-1}*")"))+
  theme_classic() +
  theme(legend.position = "none")
cleanstudentboxplot

expertboxplot <- ggplot(expertlong, aes(x = Method, y = SpermCount, fill = Method)) +
  stat_boxplot(geom = "errorbar",
               width = 0.2)+
  geom_boxplot(width = 0.5,
               alpha = 0.6,
               outlier.shape = NA) +
  geom_jitter(width = 0.2,
              size = 1, 
              alpha = 0.6) +
  facet_wrap(~Sample, labeller = label_both, 
             scales = "free_y")+
  labs(x = "Counting method",
       y = expression(Sperm~concentration~"("*times~10^6~mL^{-1}*")"))+
  theme_classic() +
  theme(legend.position = "none")
expertboxplot


#install.packages("patchwork")
#library(patchwork)

# plotting the expert and student data in the same frame for comparison 
cleanstudentboxplot/expertboxplot 
# adding titles
combinedplot <- (cleanstudentboxplot / expertboxplot) +
  plot_annotation(tag_levels = "A")
combinedplot

#beginning stats tests - normality and assumptions 
analysis_data <- manualCASA[
  complete.cases(manualCASA[columns]), ]
nrow(analysis_data) 
# calculating contrasts 
# Difference between counting methods
method_diff <- with(
  analysis_data,
  ((CASA_1 + CASA_2) -
     (Manual_1 + Manual_2)) / 2)
# Difference between semen samples
sample_diff <- with(
  analysis_data,
  ((Manual_2 + CASA_2) -
     (Manual_1 + CASA_1)) / 2)
# Interaction between method and sample
interaction_diff <- with(
  analysis_data,
  (CASA_2 - Manual_2) -
    (CASA_1 - Manual_1))

# shapiro wilk tests to determine if data follows normal distribution
# p <0.05 shows departure from normality
shapiro.test(method_diff)
shapiro.test(sample_diff)
shapiro.test(interaction_diff)
# all variables show a departure from normality, this can also be visualised with Q-Q plots 
par(mfrow = c(1, 3))
qqnorm(method_diff,
       main = "Method")
qqline(method_diff, col = "red")
qqnorm(sample_diff,
       main = "Sample")
qqline(sample_diff, col = "red")
qqnorm(interaction_diff,
       main = "Interaction")
qqline(interaction_diff, col = "red")
par(mfrow = c(1, 1))
# data is NOT normally distributed 
# as data is not normally distributed, likely due to the affects of an outlier, a standard two-way ANOVA cannot be used 
# instead an Aligned Rank Transform ANOVA could be used- a non-parametric alternative that allows us to investigate 
# the effect of counting method, effect of semen sample and interaction between counting method and semen sample 

#ART ANOVA - is there a statistically significant effect of counting method? 
#install.packages("ARTool")
#library(ARTool)

analysis_data$Student <- factor(
  seq_len(nrow(analysis_data)))
anova_long <- reshape(
  analysis_data,
  varying = columns,
  v.names = "SpermCount",
  timevar = "Condition",
  times = columns,
  idvar = "Student",
  direction = "long")
anova_long$Method <- factor(
  sub("_.*", "", anova_long$Condition),
  levels = c("Manual", "CASA"))
anova_long$Sample <- factor(
  sub(".*_", "", anova_long$Condition))

ARTmodel <- art(SpermCount ~ Method * Sample +
    Error(Student / (Method * Sample)),
  data = anova_long)
anova(ARTmodel)
summary(ARTmodel)
# there is strong evidence to suggest that there is a difference between manual and CASA counting 
# averages across two semen samples 
# evidence to suggest that there is a difference in concentration between two samples 
# also evidence to suggest that the difference between manual counting and CASA depends on semen sample being analysed 
# the discrepancy between two techniques is not consistent across both specimens 

#checking for effect of outlier 
# Identify the most extreme Manual_2 measurement
outlier <- which.max(analysis_data$Manual_2)

# Inspect that student's measurements
analysis_data[outlier, ]

# Create a sensitivity dataset
sensitivity_data <- analysis_data[-outlier, ]

# Recalculate the contrasts
method_diff_sens <- with(
  sensitivity_data,
  ((CASA_1 + CASA_2) -
     (Manual_1 + Manual_2)) / 2)
sample_diff_sens <- with(
  sensitivity_data,
  ((Manual_2 + CASA_2) -
     (Manual_1 + CASA_1)) / 2)
interaction_diff_sens <- with(
  sensitivity_data,
  (CASA_2 - Manual_2) -
    (CASA_1 - Manual_1))
# Repeat normality tests
shapiro.test(method_diff_sens)
shapiro.test(sample_diff_sens)
shapiro.test(interaction_diff_sens)
# when outlier is not included, data is normally distributed 
par(mfrow = c(1, 3))
qqnorm(method_diff_sens,
       main = "Method")
qqline(method_diff_sens, col = "red")
qqnorm(sample_diff_sens,
       main = "Sample")
qqline(sample_diff_sens, col = "red")
qqnorm(interaction_diff_sens,
       main = "Interaction")
qqline(interaction_diff_sens, col = "red")
par(mfrow = c(1, 1))
# Q-Q plots show that data is still not hugely normally distributed 

# Normality of within-student contrasts was assessed using Shapiro–Wilk tests and Q–Q plots. Substantial departures from normality prompted the use of an aligned rank transform ANOVA to investigate the effects of counting method, semen sample and their interaction, accounting for repeated measurements within students.

# now data is normally distributed, anova can be used to determine if we still see the same interactions 
sensitivity_data$Student <- factor(
  seq_len(nrow(sensitivity_data)))
sensitivity_long <- reshape(
  sensitivity_data,
  varying = columns,
  v.names = "SpermCount",
  timevar = "Condition",
  times = columns,
  idvar = "Student",
  direction = "long")
sensitivity_long$Method <- factor(
  sub("_.*", "", sensitivity_long$Condition),
  levels = c("Manual", "CASA"))
sensitivity_long$Sample <- factor(
  sub(".*_", "", sensitivity_long$Condition))

#anova for sensitivity
sensitivity_model <- aov(
  SpermCount ~ Method * Sample +
    Error(Student / (Method * Sample)),
  data = sensitivity_long)
summary(sensitivity_model)

# art for sensitivity
ARTsensitivity <- art(
  SpermCount ~ Method * Sample +
    Error(Student / (Method * Sample)),
  data = sensitivity_long)
anova(ARTsensitivity)


# post-hoc comparisons to determine whether manual and CASA measurements differ significantly within each semen sample 
ARTcomparisons <- art.con(
  ARTmodel,
  "Method:Sample",
  adjust = "holm")
ARTcomparisons
# there is a significant difference in counts between manual and CASA, even after a Holm correction 

#Bland-Altman Analysis to determine agreement between two techniques - how large is the disagreement between techniques and could the techniques be used interchangably? 
BA_diff1 <- manualCASA$CASA_1 -
  manualCASA$Manual_1
BA_diff2 <- manualCASA$CASA_2 -
  manualCASA$Manual_2
shapiro.test(BA_diff1)
shapiro.test(BA_diff2)
par(mfrow = c(1, 2))
qqnorm(BA_diff1, main = "Sample 1")
qqline(BA_diff1, col = "red")
qqnorm(BA_diff2, main = "Sample 2")
qqline(BA_diff2, col = "red")
par(mfrow = c(1, 1))
# data is not normally distributed 

which.min(BA_diff1)
which.min(BA_diff2)

# non-parametric Bland-Altman 
bias1 <- median(BA_diff1, na.rm = TRUE)
lower1 <- quantile(BA_diff1, 0.025, na.rm = TRUE)
upper1 <- quantile(BA_diff1, 0.975, na.rm = TRUE)
bias1
lower1
upper1

bias2 <- median(BA_diff2, na.rm = TRUE)
lower2 <- quantile(BA_diff2, 0.025, na.rm = TRUE)
upper2 <- quantile(BA_diff2, 0.975, na.rm = TRUE)
bias2
lower2
upper2

BA_results <- data.frame(
  Median_Difference = c(bias1, bias2),
  Lower_Limit = c(lower1, lower2),
  Upper_Limit = c(upper1, upper2),
  row.names = c("Sample 1", "Sample 2"))
round(BA_results, 3)

BA1 <- data.frame(Mean = (manualCASA$CASA_1 +
            manualCASA$Manual_1) / 2,
  Difference = BA_diff1)
BA2 <- data.frame(
  Mean = (manualCASA$CASA_2 +
            manualCASA$Manual_2) / 2,
  Difference = BA_diff2)

BAplot1 <- ggplot(BA1, aes(x = Mean,
                           y = Difference)) +
  geom_point(size = 2,
             alpha = 0.7) +
  geom_hline(yintercept = 0,
             colour = "grey60") +
  geom_hline(yintercept = bias1,
             colour = "steelblue",
             linewidth = 0.8) +
  geom_hline(yintercept = c(lower1, upper1),
             colour = "red",
             linetype = "dashed") +
  labs(x = expression("Mean concentration"~(10^6~mL^{-1})),
    y = expression("CASA - Manual"~(10^6~mL^{-1}))) +
  theme_classic()
BAplot1

BAplot2 <- ggplot(BA2, aes(x = Mean,
                           y = Difference)) +
  geom_point(size = 2,
             alpha = 0.7) +
  geom_hline(yintercept = 0,
             colour = "grey60") +
  geom_hline(yintercept = bias2,
             colour = "steelblue",
             linewidth = 0.8) +
  geom_hline(yintercept = c(lower2, upper2),
             colour = "red",
             linetype = "dashed") +
  labs(x = expression("Mean concentration"~(10^6~mL^{-1})),
    y = expression("CASA - Manual"~(10^6~mL^{-1}))) +
  theme_classic()
BAplot2

# combining plots 
common_x <- range(c(BA1$Mean, BA2$Mean),
                  na.rm = TRUE)
common_y <- range(c(BA_diff1, BA_diff2, 0),
                  na.rm = TRUE)
BAplot1 <- BAplot1 +
  coord_cartesian(xlim = common_x,
                  ylim = common_y)
BAplot2 <- BAplot2 +
  coord_cartesian(xlim = common_x,
                  ylim = common_y)
BAcombined <- (BAplot1 + BAplot2) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(
    face = "bold",
    size = 14
  ))
BAcombined

ggsave("BlandAltman_combined.png",
  plot = BAcombined,
  width = 8,
  height = 4.5,
  units = "in",
  dpi = 300)

BA_summary <- function(x) {
  c(N = sum(!is.na(x)),
    Median = median(x, na.rm = TRUE),
    Lower = quantile(x, 0.025, na.rm = TRUE),
    Upper = quantile(x, 0.975, na.rm = TRUE),
    IQR = IQR(x, na.rm = TRUE))
}

outlier <- which.min(BA_diff1)
BA_sensitivity <- rbind(
  "Sample 1 - Full" = BA_summary(BA_diff1),
  "Sample 1 - Sensitivity" = BA_summary(BA_diff1[-outlier]),
  "Sample 2 - Full" = BA_summary(BA_diff2),
  "Sample 2 - Sensitivity" = BA_summary(BA_diff2[-outlier]))
round(BA_sensitivity, 2)


# student expert comparisons 
studentmean
expertmean
# calculate bias - systematic difference between student and expert conditions 
bias <- studentmean - expertmean 
bias 
# +ve bias - overestimation relative to expert 
# -ve bias - underestimation relative to expert 
# close to 0 - little average systematic deviation 

percentage_bias <- 100 *
  (studentmean - expertmean) / expertmean
round(percentage_bias, 2)
# +..% students measures concentrations ..% higher than expert 
# -..% students measured concentration ...% lower than expert 

#mean absolute percentage error (MAPE)
# percentage bias can be misleading between over and underestimations cancel each other out 
# MAPE captures the discrepancy 
MAPE <- sapply(columns, function(x) {
  mean(
    abs(manualCASA[[x]] - expertmean[x]) /
      abs(expertmean[x]),
    na.rm = TRUE
  ) * 100
})
round(MAPE, 2)
# lower MAPE indicates that individual student measurements are on average closer to the expert reference 

# coefficients of variation 
expertSD 
studentSD 
expertCV 
studentCV
# students show inter-operator measurement variability 
# expert shows within-operator measurement variability 

#expert comparison table 
expert_comparison <- data.frame(
  ExpertMean = expertmean,
  StudentMean = studentmean,
  ExpertSD = expertSD,
  StudentSD = studentSD,
  ExpertCV = expertCV,
  Student_CV = studentCV,
  Bias = bias,
  Percentage_Bias = percentage_bias,
  MAPE = MAPE)

round(expert_comparison, 2)

expert_comparison

write.csv(round(expert_comparison, 2),
  "Expert_comparison.csv")

# comparison of which method is closer to the expert 
# expert difference between manual and casa - paired T test 
# Sample 1
expert_method1 <- t.test(
  expert$CASA_1,
  expert$Manual_1,
  paired = TRUE)
# Sample 2
expert_method2 <- t.test(
  expert$CASA_2,
  expert$Manual_2,
  paired = TRUE)
expert_method1
expert_method2
# sample 1 - p = 0.14, no significant difference between expert manual and CASA 
# sample 2 - p = 0.034, significant difference between expert manual and CASA 

expert_method_p <- c(
  Sample_1 = expert_method1$p.value,
  Sample_2 = expert_method2$p.value)
expert_adjusted_p <- p.adjust(
  expert_method_p,
  method = "holm")
expert_adjusted_p
# adjusted p values - sample 1 - p = 0.14, sample 2 - p = 0.07, neither are significant 

expert_method_results <- data.frame(
  Mean_Difference = c(
    mean(expert_diff1),
    mean(expert_diff2)),
  Lower_CI = c(
    expert_method1$conf.int[1],
    expert_method2$conf.int[1]),
  Upper_CI = c(
    expert_method1$conf.int[2],
    expert_method2$conf.int[2]),
  Raw_p = expert_method_p,
  Adjusted_p = expert_adjusted_p)
expert_method_results



test_manual1 <- t.test(manualCASA$Manual_1,
                       expert$Manual_1)

test_manual2 <- t.test(manualCASA$Manual_2,
                       expert$Manual_2)

test_CASA1 <- t.test(manualCASA$CASA_1,
                     expert$CASA_1)

test_CASA2 <- t.test(manualCASA$CASA_2,
                     expert$CASA_2)

raw_p <- c(
  Manual_1 = test_manual1$p.value,
  Manual_2 = test_manual2$p.value,
  CASA_1 = test_CASA1$p.value,
  CASA_2 = test_CASA2$p.value
)

p.adjust(raw_p, method = "holm")



