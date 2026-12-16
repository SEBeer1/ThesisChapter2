# noisy sim observed cor processing
library(dplyr)
library(boot)

setwd("/home/sol/Documents/PhD/SLCMAwork/SimulationStudy/SimStudyQ2/FullSimulation")

baseline3.results = readRDS("baselineTstatCorrectionsFullRun.rds")
baseline3.df = baseline3.results$baseline$out.df
for(i in 1:19){
  baseline3.df = rbind(baseline3.df, baseline3.results[[i + 1]]$out.df)
}

baseline3.df = baseline3.df %>%
  mutate(combo = c(rep(1, 100), rep(2, 100), rep(3, 100), rep(4, 100), rep(5, 100), rep(6,100), rep(7,100), rep(8,100), rep(9,100),
                   rep(10, 100), rep(11, 100), rep(12, 100), rep(13, 100), rep(14, 100), rep(15, 100), rep(16, 100), rep(17,100),
                   rep(18,100), rep(19,100), rep(20,100)),
         baseline = c(rep(1,2000))) 

# labels for each combo
b3.combo.labels = c(`1` = names(baseline3.results)[1], `2` = names(baseline3.results)[2], `3` = names(baseline3.results)[3],
                    `4` = names(baseline3.results)[4], `5` = names(baseline3.results)[5], `6` = names(baseline3.results)[6],
                    `7` = names(baseline3.results)[7], `8` = names(baseline3.results)[8], `9` = names(baseline3.results)[9],
                    `10` = names(baseline3.results)[10], `11` = names(baseline3.results)[11], `12` = names(baseline3.results)[12],
                    `13` = names(baseline3.results)[13], `14` = names(baseline3.results)[14], `15` = names(baseline3.results)[15],
                    `16` = names(baseline3.results)[16], `17` = names(baseline3.results)[17], `18` = names(baseline3.results)[18],
                    `19` = names(baseline3.results)[19], `20` = names(baseline3.results)[20]
)

rb3 = baseline3.df %>% group_by(combo, agree) %>%
  filter(agree == "yes") %>%
  count() %>%
  mutate(percent.agreement = n) # n/10

## bootstrap CI

boot.b3 = baseline3.df %>%
  mutate(agree_bin = ifelse(agree == "yes", 1, 0))

mean.f2 = function(d,w) sum(d$agree_bin * w)


b_list <- by(boot.b3, boot.b3$combo, \(X){
  boot(X, mean.f2, R=10000, stype = "w", strata = X$combo)  
})

boot.ci(b_list[[1]])[[4]][2:3] # larger than one?

#13 100% agreement


b3.combo.lb = c()
b3.combo.ub = c() ## when there are no covariate direct effects, always agree -> can't calculate bootstrap intervals -> skip over somehow

b3.combo.lb[1] = 1
b3.combo.ub[1] = 1

i=2
for(item in b_list[2:12]){
  b3.combo.lb[i] = boot.ci(item, type = "perc")[[4]][4]
  b3.combo.ub[i] = boot.ci(item, type = "perc")[[4]][5]
  i = i + 1
}

b3.combo.lb[13] = 1
b3.combo.ub[13] = 1


i=14
for(item in b_list[14:16]){
  b3.combo.lb[i] = boot.ci(item, type = "perc")[[4]][4]
  b3.combo.ub[i] = boot.ci(item, type = "perc")[[4]][5]
  i = i + 1
}

b3.combo.lb[17] = 1
b3.combo.ub[17] = 1

i=18
for(item in b_list[18:18]){
  b3.combo.lb[i] = boot.ci(item, type = "perc")[[4]][4]
  b3.combo.ub[i] = boot.ci(item, type = "perc")[[4]][5]
  i = i + 1
}

b3.combo.lb[19] = 1
b3.combo.ub[19] = 1

i=20
for(item in b_list[20:20]){
  b3.combo.lb[i] = boot.ci(item, type = "perc")[[4]][4]
  b3.combo.ub[i] = boot.ci(item, type = "perc")[[4]][5]
  i = i + 1
}

b3.combo.bound.df = data.frame(
  combo = 1:20,
  lb = b3.combo.lb,
  ub = b3.combo.ub
)

## how come some of these are greater than 1?

#b3.combo.bound.df = round(b3.combo.bound.df, 3)

write.csv(b3.combo.bound.df, "corrections.Tstat.bound.df.csv", row.names = F)

