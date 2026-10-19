install.packages(c(
  "readxl",
  "lme4",
  "lmerTest",
  "emmeans",
  "multcomp",
  "multcompView",
  "ggplot2",
  "dplyr",
  "readr",
  "tidyr",
  "stringr",
  "pbkrtest"))
library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(lme4)
library(lmerTest)
library(emmeans)
library(multcomp)
library(multcompView)
library(ggplot2)

raw <- read_csv("/Users/victoriatreder/Documents/DATA/INSERT FILE NAME HERE.csv",
    skip = 2,
    col_names = c(
        "Sample_I",
        "Initial",
        "Sample_F",
        "Final"),
    show_col_types = FALSE)
data <- raw
colnames(data) <-
    c("Sample_I","Initial",
      "Sample_F","Final")
initial <- data.frame(
    Sample = data$Sample_I,
    Response = as.numeric(data$Initial),
    Time = "Initial")
final <- data.frame(
    Sample = data$Sample_F,
    Response = as.numeric(data$Final),
    Time = "Final")

data_long <- bind_rows(initial, final)
cat("Rows in initial:", nrow(initial), "\n")
cat("Rows in final:", nrow(final), "\n")
cat("Rows in data_long:", nrow(data_long), "\n")
data_long <- data_long %>%
  mutate(
    Treatment = str_extract(Sample, "^[A-Z]+[0-9]+"),
    Replicate = str_extract(Sample, "(?<=\\.)\\d+$"))
data_long$Treatment <- factor(data_long$Treatment)
data_long$Replicate <- factor(data_long$Replicate)
data_long$Time <- factor(
  data_long$Time,
  levels = c("Initial", "Final"))
head(data_long)
str(data_long)
table(data_long$Treatment)
table(data_long$Time)
table(data_long$Replicate)

model <- lmer(
  Response ~ Treatment * Time +
    (1 | Treatment:Replicate),
  data = data_long,
  REML = FALSE)
  summary(model)
  anova(model)
  par(mfrow=c(2,2))

plot(model)
qqnorm(residuals(model))
qqline(residuals(model))
hist(residuals(model))

emm <- emmeans(
    model,
    ~ Treatment * Time)
pairs(
  emm,
  adjust="sidak")

cld_results <- cld(
    emm,
    Letters = letters,
    adjust = "sidak")

summary_table <-
data_long %>%
group_by(Treatment, Time) %>%
summarise(
Mean = mean(Response),
SD = sd(Response),
SE = SD/sqrt(n()),
n = n(),
.groups = "drop")
print(summary_table)

plot_data <-
 left_join(
   summary_table,
    cld_results,
    by=c("Treatment","Time"))

ggplot(
  plot_data,
  aes(
    Treatment,
    Mean,
    fill=Time))+
geom_col(
  position=position_dodge(0.8),
  width=0.7)+
geom_errorbar(
  aes(
    ymin=Mean-SE,
    ymax=Mean+SE),
  width=.2,
  position=position_dodge(0.8))+
geom_text(
  aes(
    y=Mean+SE+0.05*max(Mean),
    label=.group),
  position=position_dodge(0.8),
  size=5)+
labs(
  x="Treatment",
  y="Response")+
theme_classic(base_size=14)

write.csv(
  summary_table,
  "FILE_NAME_LMM_Summary.csv",
  row.names=FALSE)

write.csv(
  as.data.frame(cld_results),
  "FILE_NAME_LMM_Tukey_CLD.csv",
  row.names=FALSE)