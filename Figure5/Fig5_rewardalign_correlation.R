library(purrr)
#combreward=vroom("combineddual.csv")
combreward=vroom("expertfilt.csv", guess_max=50000)
combreward$sensor <- gsub("V2.6", "Halo", combreward$sensor)
combreward$sensor <- gsub("V2", "Halo", combreward$sensor)
combreward <- subset(combreward, select = -c(...1))


combreward<- combreward %>%
  dplyr::filter(Align=="reward")%>%
  group_by(Learning, Align, sensor, Animal, trial) %>%
  arrange(poke.time) %>%
  mutate(
    smoothed = slide_dbl(
      dfFP_dFF_baseline_zscore_shift,
      ~mean(.x, na.rm = TRUE),
      .before = 2,
      .after = 2,
      .complete = FALSE  # this is key — it mimics "extend"
    )
  )

onlyrewardpost= dplyr::filter(combreward, Align=="reward", poke.time>=0 & poke.time<2)
ccf_results_postrew = onlyrewardpost %>%
  group_by(Animal, Learning, trial) %>%
  group_split %>%
  map_dfr(function(df) {
    x <- df %>% dplyr::filter(sensor == "Halo") %>% pull(smoothed)
    y <- df %>% dplyr::filter(sensor == "dLight") %>% pull(smoothed)
    x_demeaned <- as.vector(scale(x, center=TRUE, scale=TRUE))
    y_demeaned <- as.vector(scale(y, center=TRUE, scale=TRUE))
    cc=ccf(x_demeaned, y_demeaned, lag.max = 50, type = "correlation", plot = FALSE)
    data.frame(
      lag = cc$lag,
      correlation = as.vector(cc$acf),
      Animal = unique(df$Animal),
      Learning = unique(df$Learning),
      trial = unique(df$trial)
    )
  })


ccf_summary_animal_rewpost= ccf_results_postrew %>%
  group_by(Learning, Animal, lag) %>%
  summarise(
    mean_corr = mean(correlation, na.rm = TRUE),
    sem = sd(correlation, na.rm = TRUE) / sqrt(n())
  )


ggplot(ccf_summary_animal_rewpost, aes(x = lag*0.05, y = mean_corr, color = Learning, fill = Learning)) +
  geom_line() +
  geom_ribbon(aes(ymin = mean_corr - sem, ymax = mean_corr + sem), alpha = 0.2, color=0) +
  facet_wrap(~Animal)+
  labs(title = "Mean Cross-Correlation ± SEM by Learning Stage",
       x = "Time (s)", y = "Correlation") +
  geom_vline(xintercept=0, linetype="dotted")+
  theme_minimal()


ccf_summary_rewpost= ccf_summary_animal_rewpost %>%
  group_by(Learning, lag) %>%
  summarise(
    sem = sd(mean_corr, na.rm = TRUE) / sqrt(n()),
    mean_corr = mean(mean_corr, na.rm = TRUE)
  )


ggplot(ccf_summary_rewpost, aes(x = lag*0.05, y = mean_corr, color = Learning, fill = Learning)) +
  geom_ribbon(aes(ymin = mean_corr - sem, ymax = mean_corr + sem), alpha = 0.15, color=0) +
  geom_vline(xintercept=0)+
  geom_line() +
  labs(title = "Mean Cross-Correlation ± SEM by Learning Stage",
       x = "Time (s)", y = "Correlation") +
  theme_classic()

######  now pre
onlyrewardpre= dplyr::filter(combreward, Align=="reward", poke.time<=0 & poke.time>-2)
ccf_results_prerew = onlyrewardpre %>%
  group_by(Animal, Learning, trial) %>%
  group_split %>%
  map_dfr(function(df) {
    x <- df %>% dplyr::filter(sensor == "Halo") %>% pull(smoothed)
    y <- df %>% dplyr::filter(sensor == "dLight") %>% pull(smoothed)
    x_demeaned <- as.vector(scale(x, center=TRUE, scale=TRUE))
    y_demeaned <- as.vector(scale(y, center=TRUE, scale=TRUE))
    cc=ccf(x_demeaned, y_demeaned, lag.max = 50, type = "correlation", plot = FALSE)
    data.frame(
      lag = cc$lag,
      correlation = as.vector(cc$acf),
      Animal = unique(df$Animal),
      Learning = unique(df$Learning),
      trial = unique(df$trial)
    )
  })


ccf_summary_animal_rewpre= ccf_results_prerew %>%
  group_by(Learning, Animal, lag) %>%
  summarise(
    mean_corr = mean(correlation, na.rm = TRUE),
    sem = sd(correlation, na.rm = TRUE) / sqrt(n())
  )


ggplot(ccf_summary_animal_rewpre, aes(x = lag*0.05, y = mean_corr, color = Learning, fill = Learning)) +
  geom_line() +
  geom_ribbon(aes(ymin = mean_corr - sem, ymax = mean_corr + sem), alpha = 0.2, color=0) +
  facet_wrap(~Animal)+
  labs(title = "Mean Cross-Correlation ± SEM by Learning Stage",
       x = "Time (s)", y = "Correlation") +
  geom_vline(xintercept=0, linetype="dotted")+
  theme_minimal()



ccf_summary_rewpre= ccf_summary_animal_rewpre %>%
  group_by(Learning, lag) %>%
  summarise(
    sem = sd(mean_corr, na.rm = TRUE) / sqrt(n()),
    mean_corr = mean(mean_corr, na.rm = TRUE)
  )


ggplot(ccf_summary_rewpre, aes(x = lag*0.05, y = mean_corr, color = Learning, fill = Learning)) +
  geom_ribbon(aes(ymin = mean_corr - sem, ymax = mean_corr + sem), alpha = 0.15, color=0) +
  geom_vline(xintercept=0)+
  geom_line() +
  labs(title = "Mean Cross-Correlation ± SEM by Learning Stage",
       x = "Time (s)", y = "Correlation") +
  theme_classic()


#####
ccf_summary_rewpre=mutate(ccf_summary_rewpre, cond="orig", Align="reward pre")
ccf_summary_rewpost=mutate(ccf_summary_rewpost, cond="orig", Align="reward post")

ccf_summary=rbind(ccf_summary_rewpre, ccf_summary_rewpost)


ccf_summary_animal_rewpost=mutate(ccf_summary_animal_rewpost, cond="orig", Align="reward post")
ccf_summary_animal_rewpre=mutate(ccf_summary_animal_rewpre, cond="orig", Align="reward pre")


ccf_summary_animal=rbind(ccf_summary_animal_rewpre, ccf_summary_animal_rewpost)

#write.csv(ccf_summary, "~/Documents/GS_Halo/MANUSCRIPT_PREP/INVIVOFIG/correlation/ccf_summary_postrew.csv")
#write.csv(ccf_summary_animal, "~/Documents/GS_Halo/MANUSCRIPT_PREP/INVIVOFIG/correlation/ccf_summary_animal_postrew.csv")


df_shuff <- dplyr::filter(ccf_summary, cond == "orig", Align=="reward pre")
df_orig  <- dplyr::filter(ccf_summary, cond == "orig", Align=="reward post")



ggplot() +
  # Original: auto color by Learning
  geom_ribbon(data = df_orig, aes(x = lag * 0.05, y = mean_corr, ymin = mean_corr - sem, ymax = mean_corr + sem, fill = Align), alpha = 0.2) +
  geom_ribbon(data = df_shuff, aes(x = lag * 0.05, y = mean_corr, ymin = mean_corr - sem, ymax = mean_corr + sem, fill = Align),  alpha = 0.2) +
  geom_line(data = df_orig, aes(x = lag * 0.05, y = mean_corr, color = Align)) +
  geom_line(data = df_shuff, aes(x = lag * 0.05, y = mean_corr, color = Align)) +
  facet_wrap(~Learning) +
  geom_vline(xintercept=0, linetype="dotted")+
  scale_color_manual(values = c("reward pre" = "#B575C2", "reward post" = "grey40")) +
  scale_fill_manual(values = c("reward pre" = "#B575C2", "reward post" = "grey40")) +
  #scale_color_manual(values = c("reward" = "#984ea3", "no reward speaker" = "grey40")) +
  #scale_fill_manual(values = c("reward" = "#984ea3", "no reward speaker" = "grey40")) +
  labs(
    title = "Mean Cross-Correlation ± SEM",
    x = "Time (s)",
    y = "Correlation"
  ) +
  theme_classic()

#ggsave("~/Documents/GS_Halo/MANUSCRIPT_PREP/INVIVOFIG/V6/prepostreward_corrtrace.pdf",  width = 5.4, height =3, dpi=300)



df_orig$Align  <- factor(df_orig$Align,
                         levels = c("reward pre", "reward post"))
df_shuff$Align <- factor(df_shuff$Align,
                         levels = c("reward pre", "reward post"))
rectangle=data.frame(Align = "reward pre")
rectangle$Align=factor(rectangle$Align,
                       levels = c("reward pre", "reward post"))
p3=ggplot() +
  # Original: auto color by Learning
  geom_rect(
    data = rectangle,  # a single-row data frame
    aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
    fill = "#f8f1e7",
    alpha = 0.8,
    inherit.aes = FALSE
  )+
  geom_ribbon(data = df_shuff, aes(x = lag * 0.05, y = mean_corr, ymin = mean_corr - sem, ymax = mean_corr + sem, fill = Learning),  alpha = 0.2) +
  geom_ribbon(data = df_orig, aes(x = lag * 0.05, y = mean_corr, ymin = mean_corr - sem, ymax = mean_corr + sem, fill = Learning), alpha = 0.2) +
  geom_line(data = df_shuff, aes(x = lag * 0.05, y = mean_corr, color = Learning)) +
  geom_line(data = df_orig, aes(x = lag * 0.05, y = mean_corr, color = Learning)) +
  facet_wrap(~Align) +
  geom_vline(xintercept=0, linetype="dotted")+
  scale_color_manual(values = c("Late" = "#133662", "Early" = "#B575C2")) +
  scale_fill_manual(values = c("Late" = "#133662", "Early" = "#B575C2")) +
  labs(
    title = "Mean Cross-Correlation ± SEM",
    x = "Time (s)",
    y = "Correlation"
  ) +
  theme_classic()

p3

#### summarize #####
ccf_peaks = ccf_summary_animal %>%
  #group_by(Animal, Learning, cond) %>%
  group_by(Animal, Learning, cond, Align) %>%
  summarise(
    peak_corr = mean_corr[which.max((mean_corr))],
    lag_at_peak = lag[which.max((mean_corr))] * 0.05,
    dip_corr = mean_corr[which.min((mean_corr))],
    lag_at_dip = lag[which.min((mean_corr))] * 0.05,
    .groups = "drop"
  )


ccf_peaks_summarize = ccf_peaks %>%
  #group_by(Learning, cond) %>%
  group_by(Learning, Align, cond) %>%
  summarise(
    mean_peak = mean(peak_corr, na.rm = TRUE),
    sd_peak=sd(peak_corr),
    mean_lag_peak = mean(lag_at_peak, na.rm = TRUE),
    sd_lag_peak=sd(lag_at_peak),
    mean_dip = mean(dip_corr, na.rm = TRUE),
    sd_dip=sd(dip_corr),
    mean_lag_dip = mean(lag_at_dip, na.rm = TRUE),
    sd_lag_dip=sd(lag_at_dip),
  )


ccf_peaks_summarize2 = ccf_summary %>%
  #group_by(Learning, cond) %>%
  group_by(Learning, Align, cond) %>%
  summarise(
    peak_corr = mean_corr[which.max((mean_corr))],
    lag_at_peak = lag[which.max((mean_corr))] * 0.05)


