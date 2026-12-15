# noisy sim observed cor processing
library(dplyr)
library(boot)

setwd("/home/sol/Documents/PhD/SLCMAwork/SimulationStudy/SimStudyQ2/FullSimulation")

baseline3.results = readRDS("baselineCorrectionsFullRun.rds")
baseline3.df = baseline3.results$baseline$out.df
for(i in 1:19){
  baseline3.df = rbind(baseline3.df, baseline3.results[[i + 1]]$out.df)
}

baseline3.df = baseline3.df %>%
  mutate(combo = c(rep(1, 1000), rep(2, 1000), rep(3, 1000), rep(4, 1000), rep(5, 1000), rep(6,1000), rep(7,1000), rep(8,1000), rep(9,1000),
                   rep(10, 1000), rep(11, 1000), rep(12, 1000), rep(13, 1000), rep(14, 1000), rep(15, 1000), rep(16, 1000), rep(17,1000),
                   rep(18,1000), rep(19,1000), rep(20,1000)),
         baseline = c(rep(1,20000))) 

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
  mutate(percent.agreement = n/10)

## bootstrap CI

boot.b3 = baseline3.df %>%
  mutate(agree_bin = ifelse(agree == "yes", 1, 0))

mean.f2 = function(d,w) sum(d$agree_bin * w)


b_list <- by(boot.b3, boot.b3$combo, \(X){
  boot(X, mean.f2, R=10000, stype = "w", strata = X$combo)  
})

boot.ci(b_list[[1]])[[4]][2:3] # larger than one?

#13 100% agreement

i=1
b3.combo.lb = c()
b3.combo.ub = c() ## when there are no covariate direct effects, always agree -> can't calculate bootstrap intervals -> skip over somehow
for(item in b_list[1:12]){
  b3.combo.lb[i] = boot.ci(item)[[4]][2]
  b3.combo.ub[i] = boot.ci(item)[[4]][3]
  i = i + 1
}

b3.combo.lb[13] = 1
b3.combo.ub[13] = 1


i=14
for(item in b_list[14:20]){
  b3.combo.lb[i] = boot.ci(item)[[4]][2]
  b3.combo.ub[i] = boot.ci(item)[[4]][3]
  i = i + 1
}




b3.combo.bound.df = data.frame(
  combo = 1:20,
  lb = b3.combo.lb,
  ub = b3.combo.ub
)

## how come some of these are greater than 1?

b3.combo.bound.df = round(b3.combo.bound.df, 3)

write.csv(b3.combo.bound.df, "corrections.bound.df.csv", row.names = F)

