library(vroom)
library(tidyr)
library(dplyr)
library(zoo)
library(ggplot2)

get_peak_and_dip_pracma3 <- function(signal, consecutive = 1) {
  n <- length(signal)
  if (n < 2) {
    return(data.frame(peak_amp = 0, dip_amp = NA, peak_idx = NA, dip_idx = NA))
  }
  
  # Find local maxima and minima
  maxs <- pracma::findpeaks(signal)
  mins <- pracma::findpeaks(-signal)
  
  # Build extrema dataframe
  extrema_df <- data.frame(amp = numeric(0), idx = integer(0))
  if (!is.null(maxs)) extrema_df <- rbind(extrema_df, data.frame(amp = maxs[,1], idx = maxs[,2]))
  if (!is.null(mins)) extrema_df <- rbind(extrema_df, data.frame(amp = -mins[,1], idx = mins[,2]))
  
  # Include edges
  edge_df <- data.frame(amp = c(signal[1], signal[n]), idx = c(1, n))
  extrema_df <- rbind(extrema_df, edge_df)
  
  # Sort by index
  extrema_df <- extrema_df[order(extrema_df$idx), ]
  
  # Ensure absolute max is always included
  abs_max_idx <- which.max(signal)
  if (!(abs_max_idx %in% extrema_df$idx)) {
    extrema_df <- rbind(extrema_df, data.frame(amp = signal[abs_max_idx], idx = abs_max_idx))
  }
  extrema_df <- extrema_df[order(extrema_df$idx), ]
  
  # Apply consecutive filtering if consecutive > 1
  if (consecutive > 1) {
    diffs <- sign(diff(signal))  # +1 = increase, -1 = decrease, 0 = flat
    r <- rle(diffs)
    ends <- cumsum(r$lengths)
    starts <- c(1, head(ends, -1) + 1)
    
    # Identify runs that are long enough
    long_runs <- which(r$lengths >= consecutive & r$values != 0)
    valid_points <- ends[long_runs] + 1  # extrema at end of long runs
    
    # Always include first, last, and extrema within 'consecutive' points of edges
    valid_points <- unique(c(1, valid_points, n,
                             which(extrema_df$idx <= consecutive),
                             which(extrema_df$idx >= n - consecutive + 1),
                             abs_max_idx))
    
    # Filter extrema
    extrema_df <- extrema_df[extrema_df$idx %in% valid_points, ]
  }
  
  # Compute differences between consecutive extrema
  delta_amp <- diff(extrema_df$amp)
  
  # Find largest positive change (peak rise)
  if (any(delta_amp > 0)) {
    max_increase <- max(delta_amp[delta_amp > 0], na.rm = TRUE)
    idx_increase <- which(delta_amp == max_increase)[1]
    peak_idx <- extrema_df$idx[idx_increase + 1]
    dip_idx  <- extrema_df$idx[idx_increase]
    dip_amp  <- extrema_df$amp[idx_increase]
  } else {
    max_increase <- 0
    peak_idx <- NA
    dip_idx  <- NA
    dip_amp  <- NA
  }
  
  data.frame(
    peak_amp = max_increase,
    dip_amp  = dip_amp,
    peak_idx = peak_idx,
    dip_idx  = dip_idx
  )
}


datearly=vroom("../250720_earlyrewardiGlu.csv")
datlate=vroom("../250720_laterewardiGlu.csv")

datearly$Frame <- NULL
datlate$Frame <- NULL
datearly$...1<- NULL
datlate$...1<- NULL
dat=rbind(datearly, datlate)

dat<- dat %>%
  dplyr::rename(poke.time = "poke time") %>%
  dplyr::rename(trial.time = "trial time")
combreward=dat

combreward <- combreward%>%
  group_by(trial, Animal, Align, Learning) %>%
  mutate(
    newspeakeron = ifelse(Speaker == 1 & lag(Speaker, default = 0) == 0 & abs(poke.time - lag(poke.time, default = NA) - 0.017) < 1e-6, poke.time, NaN),
    newspeakeroff = ifelse(Speaker == 0 & lag(Speaker, default = 1) == 1 & abs(poke.time - lag(poke.time, default = NA) - 0.017) < 1e-6, poke.time, NaN),
    newrewardpoke = ifelse(Reward == 1 & lag(Reward, default = 0) == 0 & abs(poke.time - lag(poke.time, default = NA) - 0.017) < 1e-6, poke.time, NaN),
    newactionpoke = ifelse(Action == 1 & lag(Action, default = 0) == 0 & abs(poke.time - lag(poke.time, default = NA) - 0.017) < 1e-6, poke.time, NaN),
    newdispense = ifelse(Disp == 1 & lag(Disp, default = 0) == 0 & abs(poke.time - lag(poke.time, default = NA) - 0.017) < 1e-6, poke.time, NaN),
    newdispensetrial = ifelse(Disp == 1 & lag(Disp, default = 0) == 0 & abs(poke.time - lag(poke.time, default = NA) - 0.017) < 1e-6, trial.time, NaN),
    newlick = ifelse(Spout == 1 & lag(Spout, default = 0) == 0 & abs(poke.time - lag(poke.time, default = NA) - 0.017) < 1e-6, poke.time, NaN)
  ) %>%
  ungroup()

test1<- combreward%>%
  dplyr::filter(Learning=="Late") %>%
  group_by(Animal) %>%
  summarise(numtrials=n_distinct(trial), .groups="drop")

late_trials_to_keep <- combreward %>%
  dplyr::filter(Learning == "Late", Align == "reward") %>%  # only reward-aligned Late trials
  group_by(Animal, trial) %>%
  summarise(dispensetime = max(newdispensetrial, na.rm = TRUE), .groups = "drop") %>%
  ungroup() %>%
  #mutate(maxdisp=quantile(dispensetime, 0.8)) %>%
  dplyr::filter(dispensetime <= quantile(dispensetime, 0.8)) %>%  # keep trials <= 80th percentile
  select(Animal, trial)
##maxdisp is 4.59 seconds!

combreward<- combreward%>%
  dplyr::filter(Learning != "Late") %>%
  # add Late trials that passed the filter
  bind_rows(
    combreward %>%
      dplyr::filter(Learning=="Late") %>%
      inner_join(late_trials_to_keep, by = c("Animal", "trial"))
  )

test<- combreward %>%
  dplyr::filter(Learning=="Late") %>%
  group_by(Animal) %>%
  summarise(numtrials=n_distinct(trial), .groups="drop")
test

datgroupan<- combreward%>%
  dplyr::filter((Learning == "Early" & trial < 31) | Learning != "Early") %>%
  group_by(poke.time, Align, Animal, Learning )%>%
  summarise(errordffan= sd(dfFP_dFF_baseline_shift, na.rm = TRUE)/sqrt(length(dfFP_dFF_baseline_shift)), Averagedffan=mean(dfFP_dFF_baseline_shift, na.rm = TRUE), sddffan=sd(dfFP_dFF_baseline_shift, na.rm = TRUE),
            errorzscorean= sd(dfFP_dFF_baseline_zscore_shift, na.rm = TRUE)/sqrt(length(dfFP_dFF_baseline_zscore_shift)), Averagezscorean=mean(dfFP_dFF_baseline_zscore_shift, na.rm = TRUE), sdzscorean=sd(dfFP_dFF_baseline_zscore_shift, na.rm = TRUE),
            errorztrialan= sd(dfFP_dFF_baseline_ztrial, na.rm = TRUE)/sqrt(length(dfFP_dFF_baseline_ztrial)), Averageztrialan=mean(dfFP_dFF_baseline_ztrial, na.rm = TRUE), sdztrialan=sd(dfFP_dFF_baseline_ztrial, na.rm = TRUE)) %>%
  group_by(Learning, Align, Animal) %>%
  arrange(poke.time) %>%
  mutate(
    smoothedan=sgolayfilt(Averagezscorean, p=3, n=51)
  )


datgroup<- datgroupan %>%
  group_by(poke.time, Learning, Align) %>%
  summarise(errordff= sd(Averagedffan, na.rm = TRUE)/sqrt(length(Averagedffan)), Averagedff=mean(Averagedffan, na.rm = TRUE), sddff=sd(Averagedffan, na.rm = TRUE),
            errorzscore= sd(Averagezscorean, na.rm = TRUE)/sqrt(length(Averagezscorean)), Averagezscore=mean(Averagezscorean, na.rm = TRUE), sdzscore=sd(Averagezscorean, na.rm = TRUE),
            errorztrial= sd(Averageztrialan, na.rm = TRUE)/sqrt(length(Averageztrialan)), Averageztrial=mean(Averageztrialan, na.rm = TRUE), sdztrial=sd(Averageztrialan, na.rm = TRUE)) %>%
  #mutate(smoothed = zoo::rollmean(Averageztrial, 5, fill ="extend" , align = "center"))
  group_by(Learning, Align) %>%
  arrange(poke.time) %>%
  mutate(
    smoothed = slide_dbl(
      Averagezscore,
      ~mean(.x, na.rm = TRUE),
      .before = 6,
      .after = 6,
      .complete = FALSE  # this is key — it mimics "extend"
    )
  )
datgroup$Align <- factor(datgroup$Align, levels = c("reward", "no reward ITI", "no reward speaker", "speaker off", "action poke speaker off"))

#####


p1=ggplot(data=dplyr::filter(datgroup, Align %in% c("reward", "no reward speaker")), aes(x=poke.time)) + 
  #geom_rect(aes(xmin=13, xmax =20,ymin = -Inf, ymax = Inf), fill = 'pink', alpha = 0.01) +
  #geom_rect(aes(xmin=18, xmax =20,ymin = -Inf, ymax = Inf), fill = 'green', alpha = 0.01) +
  facet_wrap(~Learning)+
  geom_line(aes(y=smoothed, colour=Align))+
  geom_vline(xintercept=0, linetype="dotted")+
  #geom_ribbon(aes(x=poke.time, y=Averagezscore, ymin=Averagezscore-errorzscore, ymax=Averagezscore+errorzscore, fill=Align), alpha=0.15)+
  geom_ribbon(aes(x=poke.time, y=smoothed, ymin=smoothed-errorzscore, ymax=smoothed+errorzscore, fill=Align), alpha=0.1)+
  #geom_xspline(aes(y=zscore), color="magenta")+
  labs(y="Z-score", x="Time (s)")+
  scale_colour_manual(values=c("reward"="#4CBB17", "no reward speaker"="turquoise", "speaker off"="darkgrey"))+
  scale_fill_manual(values=c("reward"="#4CBB17", "no reward speaker"="turquoise", "speaker off"="darkgrey"))+
  #geom_line(data=filter(datgroup, Learning=="Early", Align %in% c("reward"), sensor=="dLight"), aes(x=poke.time, y=smoothed), color="forestgreen")+
  #geom_ribbon(data=filter(datgroup, Learning=="Early", Align %in% c("reward"), sensor=="dLight"), aes(x=poke.time, y=smoothed, ymin=smoothed-errorztrial, ymax=smoothed+errorztrial), fill="forestgreen", alpha=0.1)+
  theme_classic()
p1

aligntofilt="reward"
learntofilt="Late"

latencylate=combreward %>%
  dplyr::filter(Align == "reward" & Learning=="Late" & poke.time<0) %>%
  summarise(
    mean_dispense = mean(newspeakeroff, na.rm = TRUE),
    median_dispense = median(newspeakeroff, na.rm = TRUE)
  )

library(ggnewscale)
p2=ggplot(data=dplyr::filter(datgroup, Align %in% c(aligntofilt) ), aes(x=poke.time)) + 
  geom_rect(xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf,
            fill = "#f8f1e7", alpha = 0.3, inherit.aes = FALSE)+
  #geom_rect(aes(xmin=13, xmax =20,ymin = -Inf, ymax = Inf), fill = 'pink', alpha = 0.01) +
  #geom_rect(aes(xmin=18, xmax =20,ymin = -Inf, ymax = Inf), fill = 'green', alpha = 0.01) +
  geom_line(aes(y=smoothed, colour=Learning))+
  xlim(NA, 2.5)+
  geom_vline(
    data = latencylate,
    aes(xintercept = mean_dispense),
    color = "black",
    linetype = "dotted"
  ) +
  #geom_vline(xintercept=latencylate$median_dispense, linetype="dotted", color="#2166ac")+
  #geom_vline(xintercept=latencyearly$median_dispense, linetype="dotted", color="#ff7f00")+
  geom_ribbon(aes(x=poke.time, y=smoothed, ymin=smoothed-errorzscore, ymax=smoothed+errorzscore, fill=Learning), alpha=0.1)+
  #geom_xspline(aes(y=zscore), color="magenta")+
  labs(y="Z-score", x="Time (s)")+
  scale_color_manual(name = "Learning", values = c("Early" = "#6cbd59", "Late" = "#2e5c25")) +
  scale_fill_manual(name = "Learning", values = c("Early" = "#6cbd59", "Late" = "#2e5c25"))+
  new_scale_color()+
  #scale_color_manual(name = "Poke Type", values = c("lick" = "green", "action poke" = "purple", "dispense"="grey", "speaker"="brown", "reward poke"="salmon")) +
  theme_classic()
p2
#ggsave("~/Documents/GS_Halo/MANUSCRIPT_PREP/INVIVOFIG/suppfig/iGlu/earlyvlate_dualcolor_average_reward.pdf",  width = 3, height =2, dpi=300)


### NOW MAX INCREASE ANALYSIS
aligntofilt="reward"

datgroupauc<- datgroupan %>%
  dplyr::filter(poke.time<=0&poke.time>-2) %>%
  group_by(Animal, Learning, Align) %>%
  summarise(get_peak_and_dip_pracma3(smoothedan, 3))

aucgroup<- group_by(datgroupauc, Learning, Align) %>%
  summarise(Meanpeak=mean(peak_amp), stdpeak=sd(peak_amp), Meandip=mean(dip_amp), stddip=sd(dip_amp))

datgroupauc=dplyr::filter(datgroupauc, Align %in% aligntofilt)
aucgroup=dplyr::filter(aucgroup, Align %in% aligntofilt)


datgroupauc$timing="pre"
aucgroup$timing="pre"

datgroupauc2<- datgroupan %>%
  dplyr::filter(poke.time>=0 &poke.time<2) %>%
  group_by(Animal, Learning, Align) %>%
  summarise(get_peak_and_dip_pracma3(smoothedan, 3))
#summarise(response= max(Averagezscorean)-min(Averagezscorean))

aucgroup2<- group_by(datgroupauc2, Learning, Align) %>%
  summarise(Meanpeak=mean(peak_amp), stdpeak=sd(peak_amp), Meandip=mean(dip_amp), stddip=sd(dip_amp))

datgroupauc2=dplyr::filter(datgroupauc2, Align %in% aligntofilt)
aucgroup2=dplyr::filter(aucgroup2, Align %in% aligntofilt)

datgroupauc2$timing="post"
aucgroup2$timing="post"

datgroupauc=rbind(datgroupauc, datgroupauc2)
aucgroup=rbind(aucgroup, aucgroup2)

datgroupauc$timing=factor(datgroupauc$timing, levels=c("pre", "post"))
aucgroup$timing=factor(aucgroup$timing, levels=c("pre", "post"))


t_labels <- datgroupauc %>%
  select(-dip_amp, -dip_idx, -peak_idx) %>%
  pivot_wider(names_from = Learning, values_from = peak_amp) %>%
  group_by(timing) %>%
  summarise(
    p_value = t.test(Early, Late, paired = TRUE)$p.value,
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    label = paste0("p = ", signif(p_value, 3))
  )

rect_data <- datgroupauc %>%
  dplyr::ungroup() %>%              # remove all grouping first
  dplyr::filter(timing == "pre") %>%  # optional: only pre
  dplyr::select(timing) %>%   # only keep facet variables
  dplyr::distinct() %>%               # one row per facet combination
  dplyr::mutate(xmin = -Inf, xmax = Inf,
                ymin = -Inf, ymax = Inf)



p7=ggplot(datgroupauc, aes(x = Learning, y = peak_amp, group=Animal)) +
  geom_rect(
    data = rect_data,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = "#f8f1e7",
    alpha = 0.8,
    inherit.aes = FALSE
  ) +
  geom_point(color = "grey70", fill = "white", size = 2, shape = 21) +
  geom_line(color = "grey70", alpha = 0.5) +
  facet_wrap(~timing, nrow=1, scales="free_y")+
  # Add group Means and SDs from timing_group
  geom_point(data = aucgroup,
             aes(x = Learning, y = Meanpeak, color=Learning),
             size = 3,
             inherit.aes = FALSE) +
  geom_errorbar(data = aucgroup,
                aes(x = Learning, ymin = Meanpeak - stdpeak, ymax = Meanpeak + stdpeak, color=Learning),
                width = 0.1,
                inherit.aes = FALSE) +
  stat_compare_means(
    method = "t.test",
    paired = TRUE,
    label = "p.format",       # show formatted p-values (e.g., p = 0.012)
    comparisons = list(c("Early", "Late")),
    #label.y = max(datgroupauc$peak_amp) + 0.5  # vertical position of labels
  ) +
  scale_color_manual(name = "Learning", values = c("Early" = "#6cbd59", "Late" = "#2e5c25")) +
  scale_fill_manual(name = "Learning", values = c("Early" = "#6cbd59", "Late" = "#2e5c25"))+
  #scale_fill_manual(values=c(Halo="magenta", dLight="forestgreen"))+
  theme_classic() +
  expand_limits(y = max(datgroupauc$peak_amp) + 0.5)+
  theme(
    #axis.title.y = element_text(size = 12),
    #axis.title.x = element_text(size = 12),
    #axis.text.y = element_text(size = 12, colour = "black"),
    strip.text = element_blank(),
    strip.background = element_blank(),
    legend.position="none"
  )
p7


##### AUC REWARDED VS UNREWARDED ###
datgroupauc<- datgroupan %>%
  dplyr::filter(poke.time>=0 & poke.time<5 ) %>%
  group_by(Animal, Learning, Align) %>%
  summarise(AUC= trapz(poke.time, Averagezscorean))

aucgroup<- group_by(datgroupauc, Learning,Align) %>%
  summarise(Meanauc=mean(AUC), stdauc=sd(AUC))

datgroupauc=dplyr::filter(datgroupauc, Align %in% c("reward", "no reward speaker"))
aucgroup=dplyr::filter(aucgroup, Align %in% c("reward", "no reward speaker"))

p9=ggplot(datgroupauc, aes(x = Align, y = AUC, group=Animal)) +
  # geom_rect(aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf), 
  #            fill = "lightyellow", alpha = 0.3, inherit.aes = FALSE)+
  geom_point(color = "grey70", fill = "white", size = 2, shape = 21) +
  geom_line(color = "grey70", alpha = 0.5) +
  facet_grid(~Learning)+
  # Add group Means and SDs from timing_group
  geom_point(data = aucgroup,
             aes(x = Align, y = Meanauc, color=Align),
             size = 3,
             inherit.aes = FALSE) +
  geom_errorbar(data = aucgroup,
                aes(x = Align, ymin = Meanauc - stdauc, ymax = Meanauc + stdauc, color=Align),
                width = 0.1,
                inherit.aes = FALSE) +
  
  stat_compare_means(
    method = "t.test",
    paired = TRUE,
    #label="p.signif",
    label = "p.format",
    comparisons = list(c("no reward speaker", "reward")),
    aes(group = Align),  # This is to try to get separate tests by Learning
    # But better to use 'facet' grouping below
  ) +
  scale_colour_manual(values=c("reward"="green", "no reward speaker"="turquoise"))+
  scale_fill_manual(values=c("reward"="green", "no reward speaker"="turquoise"))+
  #scale_fill_manual(values=c(Halo="magenta", dLight="forestgreen"))+
  theme_classic() +
  theme(
    axis.title.y = element_text(size = 12),
    axis.title.x = element_text(size = 12),
    axis.text.y = element_text(size = 12, colour = "black"),
    axis.text.x = element_text(size = 12, colour = "black"),
    strip.text = element_text(size = 12)
  )
p9


#combined plots
library(patchwork)
theme_common <- theme_classic(base_size = 10) +
  theme(
    plot.title = element_blank(),
    axis.title = element_text(size = 10),
    axis.text  = element_text(size = 10, color = "black"),
    legend.position="none",
    strip.text=element_blank()
  )

combined <- (p1+p9+p2+p5+p7) +
  plot_layout(widths=c(3.2, 1, 1.6, 1.5, 1.5), axes="collect", nrow=1) &
  theme_common
combined

ggsave(
  "combined_igluplots_expertfilt.pdf",
  dpi=300,
  width = 11,   # in centimeters
  height = 2.25,     # adjust as needed
)






##### heatmaps now ###############
dat=read.csv("../250720_laterewardiGlu_speakeron.csv") #this is only late

dat <- dat%>%
  group_by(trial, Animal) %>%
  mutate(
    newspeakeron = ifelse(Speaker == 1 & lag(Speaker, default = 0) == 0 & abs(trial.time - lag(trial.time, default = NA) - 0.017) < 1e-6, trial.time, NaN),
    newspeakeroff = ifelse(Speaker == 0 & lag(Speaker, default = 1) == 1 & abs(trial.time - lag(trial.time, default = NA) - 0.017) < 1e-6, trial.time, NaN),
    newrewardpoke = ifelse(Reward == 1 & lag(Reward, default = 0) == 0 & abs(trial.time - lag(trial.time, default = NA) - 0.017) < 1e-6, trial.time, NaN),
    newactionpoke = ifelse(Action == 1 & lag(Action, default = 0) == 0 & abs(trial.time - lag(trial.time, default = NA) - 0.017) < 1e-6, trial.time, NaN),
    dispense = ifelse(Disp == 1 & lag(Disp, default = 0) == 0 & abs(trial.time - lag(trial.time, default = NA) - 0.017) < 1e-6, trial.time, NaN),
    newlick = ifelse(Spout == 1 & lag(Spout, default = 0) == 0 & abs(trial.time - lag(trial.time, default = NA) - 0.017) < 1e-6, trial.time, NaN),
    reward_while_speaker = ifelse(Reward == 1 & lag(Reward, default = 0) == 0 & Speaker == 1 & abs(trial.time - lag(trial.time, default = NA) - 0.017) < 1e-6, trial.time, NaN)
  ) %>%
  group_modify(~ {
    df <- .
    reward_times <- df$reward_while_speaker
    keep_idx <- rep(FALSE, length(reward_times))
    last_time <- -Inf
    
    for (i in seq_along(reward_times)) {
      time <- reward_times[i]
      if (!is.nan(time) && (time - last_time >= 2)) {
        keep_idx[i] <- TRUE
        last_time <- time
      }
    }
    
    df$norewardspeaker <- ifelse(keep_idx, df$reward_while_speaker, NaN)
    return(df)
  }) %>%
  ungroup()

#### REWARD HEATMAP NOW ########
rewarddelivered=dplyr::filter(dat, !is.nan(dispense))
rewardyes= rewarddelivered %>%
  #group_by(Animal) %>%
  arrange(dispense)%>%
  mutate(SortOrder = row_number()) %>%
  select(c("Animal", "trial", "SortOrder", "dispense"))

datsortedreward <- dat %>%
  left_join(rewardyes, by = c("Animal", "trial"))
tilewidth=head(dat$trial.time)[2]-head(dat$trial.time)[1]
p12=ggplot(datsortedreward, aes(trial.time, SortOrder)) +                           # Create heatmap with ggplot2
  geom_tile(aes(fill = dfFP_dFF_baseline_ztrial), width=tilewidth)+
  #scale_fill_gradient(low = "white", high = "darkred")+
  #scale_fill_distiller(palette="Purples", direction=-1)+
  scale_fill_continuous(type = "viridis")+
  geom_line(data=rewardyes, aes(x=dispense, y=SortOrder))+
  theme_minimal()+
  xlim(-1, 30)+
  #facet_grid(~Animal)+
  xlab("Time(s)")+
  ylab("Trial")+
  scale_fill_viridis_b(limits=c(-2, 2), breaks=seq(-2,2,by=0.5),
                       labels = c("-2", "", "", "",  "0", "", "", "", "2"),
                       guide = guide_colorbar(
                         title = "Z score",
                         reverse = TRUE,
                         barwidth = 0.5,     # narrower legend
                         barheight = 6))+  # fewer visible labels
  #scale_fill_viridis_b(limits=c(-2, 2), breaks=seq(-2,2,by=0.25))+
  #coord_equal()+
  guides(fill=guide_legend(title="Z score", reverse=T))+
  theme(axis.text.x = element_text(size=16), axis.text.y = element_text(size=16),
        axis.ticks.y=element_blank(), axis.title.y=element_text(size=16),
        axis.title.x=element_text(size=16)) #remove y axis ticks
p12




p13=ggplot(datsortedreward, aes(trial.time, SortOrder)) +
  geom_tile(aes(fill = factor(Reward)), width = tilewidth) +
  geom_line(data = rewardyes, aes(x = dispense, y = SortOrder)) +
  scale_fill_manual(
    values = c("0" = "white", "1" = "black"),   # Or pick any two distinct colors
    name = "Spout",
    labels = c("0" = "", "1" = "Reward")
  ) +
  theme_minimal() +
  xlim(-1, 30) +
  xlab("Time(s)") +
  ylab("Trial") +
  theme(
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 16),
    axis.ticks.y = element_blank(),
    axis.title.y = element_text(size = 16),
    axis.title.x = element_text(size = 16),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 12)
  )
p13
###
combined=p13+p12
combined
ggsave(
  "heatmap_igluplots_late.pdf",
  dpi=300,
  width = 10,   # in centimeters
  height = 5,     # adjust as needed
)


####
combreward= dplyr::filter(combreward, (Learning == "Early" & trial < 31) | Learning != "Early")

datcomb=combreward
earlyrew=dplyr::filter(datcomb, Learning=="Early", Align=="reward", Animal=="LT370")

tilewidth=head(earlyrew$trial.time)[2]-head(earlyrew$trial.time)[1]

p10=ggplot(earlyrew, aes(poke.time, trial)) +                           # Create heatmap with ggplot2
  geom_tile(aes(fill = dfFP_dFF_baseline_zscore_shift), width=tilewidth, height=1)+
  #scale_fill_gradient(low = "white", high = "darkred")+
  #scale_fill_distiller(palette="Purples", direction=-1)+
  #facet_grid(~Animal)+
  facet_wrap(~Animal, ncol=2, scales="free_y")+
  #facet_wrap(~Animal, ncol=2)+
  scale_fill_continuous(type = "viridis")+
  #geom_line(data=rewardyes, aes(x=dispense, y=SortOrder))+
  theme_classic()+
  #xlim(-2.5, 6)+
  xlab("Time(s)")+
  ylab("Trial")+
  scale_fill_viridis_b(limits=c(-2, 2.5), breaks=seq(-2, 2.5,by=0.5))+
  #coord_fixed()+
  scale_y_reverse()+
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", size = 0.5) +  # Add dotted line at time 0
  guides(fill=guide_legend(title="Z score", reverse=T))+
  theme(axis.text.x = element_text(size=16), axis.text.y = element_text(size=16),
        axis.ticks.y=element_blank(), axis.title.y=element_text(size=16), 
        axis.title.x=element_text(size=16) #remove y axis ticks
  )
p10

p11=ggplot(earlyrew, aes(x=poke.time, trial)) +
  geom_tile(aes(fill = factor(Reward)), width = tilewidth, height=1) +
  facet_wrap(~Animal, ncol=2, scales="free_y")+
  scale_fill_manual(
    values = c("0" = "white", "1" = "black"),   # Or pick any two distinct colors
    #name = "Reward",
    labels = c("0" = "", "1" = "Reward")
  ) +
  theme_classic() +
  xlab("Time(s)") +
  ylab("Trial") +
  scale_y_reverse()+
  theme(
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 16),
    axis.ticks.y = element_blank(),
    axis.title.y = element_text(size = 16),
    axis.title.x = element_text(size = 16),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 12)
  )

p11

combined= (p11/p10)
combined
ggsave(
  "heatmap_igluplots_early370.pdf",
  dpi=300,
  width = 5,   # in centimeters
  height = 5,     # adjust as needed
)

