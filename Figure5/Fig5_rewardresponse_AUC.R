library(vroom)
library(signal)
library(slider)
combreward=vroom("expertfilt.csv", guess_max=50000)
#combreward=vroom("combineddual.csv")
combreward$sensor <- gsub("V2.6", "Halo", combreward$sensor)
combreward$sensor <- gsub("V2", "Halo", combreward$sensor)


test=dplyr::filter (combreward, Align=="reward", Learning=="Late", sensor=="Halo")
test=dplyr::filter (combreward, Align=="reward", Learning=="Late", sensor=="dLight")
test=dplyr::filter (combreward, Align=="reward", Learning=="Early", sensor=="Halo")
test=dplyr::filter (combreward, Align=="reward", Learning=="Early", sensor=="dLight")




datgroupan<- combreward%>%
  group_by(sensor, poke.time, Align, Animal, Learning )%>%
  summarise(errordffan= sd(dfFP_dFF_baseline_shift, na.rm = TRUE)/sqrt(length(dfFP_dFF_baseline_shift)), Averagedffan=mean(dfFP_dFF_baseline_shift, na.rm = TRUE), sddffan=sd(dfFP_dFF_baseline_shift, na.rm = TRUE),
            errorzscorean= sd(dfFP_dFF_baseline_zscore_shift, na.rm = TRUE)/sqrt(length(dfFP_dFF_baseline_zscore_shift)), Averagezscorean=mean(dfFP_dFF_baseline_zscore_shift, na.rm = TRUE), sdzscorean=sd(dfFP_dFF_baseline_zscore_shift, na.rm = TRUE),
            errorztrialan= sd(dfFP_dFF_baseline_ztrial, na.rm = TRUE)/sqrt(length(dfFP_dFF_baseline_ztrial)), Averageztrialan=mean(dfFP_dFF_baseline_ztrial, na.rm = TRUE), sdztrialan=sd(dfFP_dFF_baseline_ztrial, na.rm = TRUE)) %>%
  group_by(Learning, Align, sensor, Animal) %>%
  arrange(poke.time) %>%
  mutate(
    smoothedan=sgolayfilt(Averagezscorean, p=3, n=19)
  )


datgroup<- datgroupan %>%
  group_by(poke.time, Learning, Align, sensor) %>%
  summarise(errordff= sd(Averagedffan, na.rm = TRUE)/sqrt(length(Averagedffan)), Averagedff=mean(Averagedffan, na.rm = TRUE), sddff=sd(Averagedffan, na.rm = TRUE),
            errorzscore= sd(Averagezscorean, na.rm = TRUE)/sqrt(length(Averagezscorean)), Averagezscore=mean(Averagezscorean, na.rm = TRUE), sdzscore=sd(Averagezscorean, na.rm = TRUE),
            errorztrial= sd(Averageztrialan, na.rm = TRUE)/sqrt(length(Averageztrialan)), Averageztrial=mean(Averageztrialan, na.rm = TRUE), sdztrial=sd(Averageztrialan, na.rm = TRUE)) %>%
  group_by(Learning, Align, sensor) %>%
  arrange(poke.time) %>%
  mutate(
    smoothed = slide_dbl(
      Averagezscore,
      ~mean(.x, na.rm = TRUE),
      .before = 2,
      .after = 2,
      .complete = FALSE  # this is key — it mimics "extend"
    )
  )
datgroup$Align <- factor(datgroup$Align, levels = c("reward", "no reward ITI", "no reward speaker", "speaker off", "action poke speaker off"))
datgroup$sensor <- factor(datgroup$sensor, levels = c("Halo", "dLight"))
datgroupan$Align <- factor(datgroupan$Align, levels = c("reward", "no reward ITI", "no reward speaker", "speaker off", "action poke speaker off"))
datgroupan$sensor <- factor(datgroupan$sensor, levels = c("Halo", "dLight"))
###
p1=ggplot(data=dplyr::filter(datgroup, Learning=="Early", Align %in% c("reward", "no reward speaker") & !(Align=="reward" & sensor=="dLight")), aes(x=poke.time)) + 
  geom_ribbon(aes(x=poke.time, y=smoothed, ymin=smoothed-errorzscore, ymax=smoothed+errorzscore, fill=Align), alpha=0.1)+
  geom_line(aes(y=smoothed, colour=Align))+
  facet_wrap(~sensor, scales = "free_y")+
  geom_vline(xintercept=0, linetype="dotted")+
  xlim(-1,5)+
  labs(y="Z-score", x="Time (s)")+
  scale_colour_manual(values=c("reward"="#c8307e", "no reward speaker"="grey40"))+
  scale_fill_manual(values=c("reward"="#c8307e", "no reward speaker"="grey40"))+
  geom_ribbon(data=dplyr::filter(datgroup, Learning=="Early", Align %in% c("reward"), sensor=="dLight"), aes(x=poke.time, y=smoothed, ymin=smoothed-errorzscore, ymax=smoothed+errorzscore), fill="#6cbd59", alpha=0.1)+
  geom_line(data=dplyr::filter(datgroup, Learning=="Early", Align %in% c("reward"), sensor=="dLight"), aes(x=poke.time, y=smoothed), color="#6cbd59")+
  theme_classic()+
  theme(
    strip.text = element_blank(),
    strip.background = element_blank(),
    legend.position="none")
p1

#for late
p2=ggplot(data=dplyr::filter(datgroup, Learning=="Late", Align %in% c("reward", "no reward speaker") & !(Align=="reward" & sensor=="dLight")), aes(x=poke.time)) + 
  geom_ribbon(aes(x=poke.time, y=smoothed, ymin=smoothed-errorzscore, ymax=smoothed+errorzscore, fill=Align), alpha=0.1)+
  geom_line(aes(y=smoothed, colour=Align))+
  facet_wrap(~sensor, scales = "free_y")+
  geom_vline(xintercept=0, linetype="dotted")+
  xlim(-1,5)+
  labs(y="Z-score", x="Time (s)")+
  scale_colour_manual(values=c("reward"="#c8307e", "no reward speaker"="grey40", "speaker off"="darkgrey"))+
  scale_fill_manual(values=c("reward"="#c8307e", "no reward speaker"="grey40", "speaker off"="darkgrey"))+
  geom_ribbon(data=dplyr::filter(datgroup, Learning=="Late", Align %in% c("reward"), sensor=="dLight"), aes(x=poke.time, y=smoothed, ymin=smoothed-errorzscore, ymax=smoothed+errorzscore), fill="#6cbd59", alpha=0.1)+
  geom_line(data=dplyr::filter(datgroup, Learning=="Late", Align %in% c("reward"), sensor=="dLight"), aes(x=poke.time, y=smoothed), color="#6cbd59")+
  theme_classic()+
  theme(
    strip.text = element_blank(),
    strip.background = element_blank(),
    legend.position="none")
p2

### now aucs
######
library(pracma)

datgroupauc<- datgroupan %>% #change to filt
  dplyr::filter(poke.time>=0 & poke.time<5) %>%
  group_by(Animal, Learning, Align, sensor) %>%
  summarise(AUC= trapz(poke.time, Averagezscorean))

aucgroup<- group_by(datgroupauc, Learning, sensor, Align) %>%
  summarise(Meanauc=mean(AUC), stdauc=sd(AUC))

datgroupauc=dplyr::filter(datgroupauc, Align %in% c("reward", "no reward speaker"))
aucgroup=dplyr::filter(aucgroup, Align %in% c("reward", "no reward speaker"))

datgroupauc$Align <- factor(datgroupauc$Align, levels = c("no reward speaker", "reward"))
aucgroup$Align <- factor(aucgroup$Align, levels = c("no reward speaker", "reward"))

datgroupauc$sensor <- factor(datgroupauc$sensor, levels = c("Halo", "dLight"))
aucgroup$sensor <- factor(aucgroup$sensor, levels = c("Halo", "dLight"))


t_labels <- datgroupauc %>%
  pivot_wider(names_from = Align, values_from = AUC) %>%
  group_by(Learning, sensor) %>%
  summarise(
    p_value = t.test(reward, `no reward speaker`, paired = TRUE)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    label = paste0("p = ", signif(p_value, 3))
  )

learntoalign="Early"
p3=ggplot(dplyr::filter(datgroupauc, Learning==learntoalign), aes(x = Align, y = AUC, group=Animal)) +
  geom_point(color = "grey70", fill = "white", size = 2, shape = 21) +
  geom_line(color = "grey70", alpha = 0.5) +
  facet_wrap(Learning~sensor, nrow=1, scales="free_y")+
  # Add group Means and SDs from timing_group
  geom_point(data = dplyr::filter(aucgroup, Learning==learntoalign),
             aes(x = Align, y = Meanauc, color=Align),
             size = 3,
             inherit.aes = FALSE) +
  geom_errorbar(data = dplyr::filter(aucgroup, Learning==learntoalign),
                aes(x = Align, ymin = Meanauc - stdauc, ymax = Meanauc + stdauc, color=Align),
                width = 0.1,
                inherit.aes = FALSE) +
  geom_text(data = dplyr::filter(t_labels, Learning==learntoalign), aes(x = 1.5, y = max(datgroupauc$AUC), label = label), inherit.aes = FALSE)+
  theme_classic() +
  scale_colour_manual(values=c("reward"="#c8307e", "no reward speaker"="grey40", "speaker off"="darkgrey"))+
  scale_fill_manual(values=c("reward"="#c8307e", "no reward speaker"="grey40", "speaker off"="darkgrey"))+
  theme(
    strip.text = element_blank(),
    strip.background = element_blank(),
    legend.position="none")
p3

learntoalign="Late"
p4=ggplot(dplyr::filter(datgroupauc, Learning==learntoalign), aes(x = Align, y = AUC, group=Animal)) +
  geom_point(color = "grey70", fill = "white", size = 2, shape = 21) +
  geom_line(color = "grey70", alpha = 0.5) +
  facet_wrap(Learning~sensor, nrow=1, scales="free_y")+
  # Add group Means and SDs from timing_group
  geom_point(data = dplyr::filter(aucgroup, Learning==learntoalign),
             aes(x = Align, y = Meanauc, color=Align),
             size = 3,
             inherit.aes = FALSE) +
  geom_errorbar(data = dplyr::filter(aucgroup, Learning==learntoalign),
                aes(x = Align, ymin = Meanauc - stdauc, ymax = Meanauc + stdauc, color=Align),
                width = 0.1,
                inherit.aes = FALSE) +
  geom_text(data = dplyr::filter(t_labels, Learning==learntoalign), aes(x = 1.5, y = max(datgroupauc$AUC), label = label), inherit.aes = FALSE)+
  theme_classic() +
  scale_colour_manual(values=c("reward"="#c8307e", "no reward speaker"="grey40", "speaker off"="darkgrey"))+
  scale_fill_manual(values=c("reward"="#c8307e", "no reward speaker"="grey40", "speaker off"="darkgrey"))+
  theme(
    strip.text = element_blank(),
    strip.background = element_blank(),
    legend.position="none")
p4

library(patchwork)
theme_common <- theme_classic(base_size = 10) +
  theme(
    plot.title = element_blank(),
    axis.title = element_text(size = 12),
    axis.text  = element_text(size = 10, color = "black"),
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    legend.position="none",
    strip.text=element_blank()
  )
combined <- (p1+p2)/ (p3+p4) +
  plot_layout(heights = c(1.5, 1), guides = "collect") &
  theme_common
combined

ggsave(
  "V2dual/early_late_rewunrew_auc_allglucomb_fix.pdf",
  dpi=300,
  width = 7,   # in centimeters
  height = 3.5,     # adjust as needed
)
