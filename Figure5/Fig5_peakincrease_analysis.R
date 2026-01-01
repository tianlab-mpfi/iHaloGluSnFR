library(dplyr)
library(vroom)
library(ggplot2)
library(purrr)
library(slider)
library(signal)


combreward=vroom("expertfilt.csv", guess_max=50000)
combreward$sensor <- gsub("V2.6", "Halo", combreward$sensor)
combreward$sensor <- gsub("V2", "Halo", combreward$sensor)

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



datgroup<- datgroupan%>%
  group_by(poke.time, Learning, Align, sensor) %>%
  summarise(errordff= sd(Averagedffan, na.rm = TRUE)/sqrt(length(Averagedffan)), Averagedff=mean(Averagedffan, na.rm = TRUE), sddff=sd(Averagedffan, na.rm = TRUE),
            errorzscore= sd(Averagezscorean, na.rm = TRUE)/sqrt(length(Averagezscorean)), Averagezscore=mean(Averagezscorean, na.rm = TRUE), sdzscore=sd(Averagezscorean, na.rm = TRUE),
            errorztrial= sd(Averageztrialan, na.rm = TRUE)/sqrt(length(Averageztrialan)), Averageztrial=mean(Averageztrialan, na.rm = TRUE), sdztrial=sd(Averageztrialan, na.rm = TRUE)) %>%
  #mutate(smoothed = zoo::rollmean(Averageztrial, 5, fill ="extend" , align = "center"))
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


latencylate <- combreward %>%
  dplyr::filter(
    Align == "reward",
    Learning == "Late",
    poke.time < 0
  ) %>%
  group_by(sensor) %>%   # <— now per sensor
  summarise(
    mean_dispense = mean(newspeakeroff, na.rm = TRUE),
    median_dispense = median(newspeakeroff, na.rm = TRUE),
    .groups = "drop"
  )


library(ggnewscale)
aligntofilt="reward"
learntofilt="Late"
datgroup$sensor=factor(datgroup$sensor, levels=c("Halo",  "dLight"))
combreward$sensor=factor(combreward$sensor, levels=c("Halo", "dLight"))
latencylate$sensor=factor(latencylate$sensor, levels=c("Halo",  "dLight"))

p1=ggplot(data=dplyr::filter(datgroup, Align %in% c(aligntofilt) ), aes(x=poke.time)) + 
  geom_rect(
    data = data.frame(xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf), 
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = "#f8f1e7", alpha = 0.8,
    inherit.aes = FALSE
  )+
  geom_ribbon(aes(x=poke.time, y=smoothed, ymin=smoothed-errorzscore, ymax=smoothed+errorzscore, fill=Learning), alpha=0.1)+
  geom_line(aes(y=smoothed, colour=Learning))+
  facet_wrap(~sensor, scales = "free_y", ncol=3)+
  xlim(-2, 2)+
  #geom_vline(xintercept=0, linetype="dotted")+
  geom_vline(
    data = latencylate,
    aes(xintercept = mean_dispense),
    color = "#8e1f63",
    linetype = "dotted"
  ) +
  labs(y="Z-score", x="Time (s)")+
  scale_color_manual(name = "Learning", values = c("Early" = "#ff5cab", "Late" = "#8e1f63")) +
  scale_fill_manual(name = "Learning", values = c("Early" = "#ff5cab", "Late" = "#8e1f63"))+
  new_scale_color()+
  theme_classic()+
  theme(legend.position="none")
p1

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


## peak response reward ###
aligntofilt="reward"

datgroupauc<- datgroupan%>%
  dplyr::filter(poke.time<=0&poke.time>-2) %>%
  group_by(Animal, Learning, Align, sensor) %>%
  summarise(get_peak_and_dip_pracma3(smoothedan, 3))

aucgroup<- group_by(datgroupauc, Learning, sensor, Align) %>%
  summarise(Meanpeak=mean(peak_amp), stdpeak=sd(peak_amp), Meandip=mean(dip_amp), stddip=sd(dip_amp))

datgroupauc=dplyr::filter(datgroupauc, Align %in% aligntofilt)
aucgroup=dplyr::filter(aucgroup, Align %in% aligntofilt)


datgroupauc$timing="pre"
aucgroup$timing="pre"

datgroupauc2<- datgroupan %>%
  dplyr::filter(poke.time>=0 &poke.time<2) %>%
  group_by(Animal, Learning, Align, sensor) %>%
  summarise(get_peak_and_dip_pracma3(smoothedan, 3))
#summarise(response= max(Averagezscorean)-min(Averagezscorean))

aucgroup2<- group_by(datgroupauc2, Learning, sensor, Align) %>%
  summarise(Meanpeak=mean(peak_amp), stdpeak=sd(peak_amp), Meandip=mean(dip_amp), stddip=sd(dip_amp))


datgroupauc2=dplyr::filter(datgroupauc2, Align %in% aligntofilt)
aucgroup2=dplyr::filter(aucgroup2, Align %in% aligntofilt)

datgroupauc2$timing="post"
aucgroup2$timing="post"

datgroupauc=rbind(datgroupauc, datgroupauc2)
aucgroup=rbind(aucgroup, aucgroup2)

datgroupauc$timing=factor(datgroupauc$timing, levels=c("pre", "post"))
aucgroup$timing=factor(aucgroup$timing, levels=c("pre", "post"))

datgroupauc$sensor <- factor(datgroupauc$sensor, levels = c("Halo", "dLight"))
aucgroup$sensor <- factor(aucgroup$sensor, levels = c("Halo", "dLight"))


t_labels <- datgroupauc %>%
  select(-dip_amp, -dip_idx, -peak_idx) %>%
  pivot_wider(names_from = Learning, values_from = peak_amp) %>%
  group_by(timing, sensor) %>%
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
  dplyr::select(timing, sensor) %>%   # only keep facet variables
  dplyr::distinct() %>%               # one row per facet combination
  dplyr::mutate(xmin = -Inf, xmax = Inf,
                ymin = -Inf, ymax = Inf)



p2=ggplot(datgroupauc, aes(x = Learning, y = peak_amp, group=Animal)) +
  geom_rect(
    data = rect_data,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = "#f8f1e7",
    alpha = 0.8,
    inherit.aes = FALSE
  ) +
  geom_point(color = "grey70", fill = "white", size = 2, shape = 21) +
  geom_line(color = "grey70", alpha = 0.5) +
  facet_wrap(sensor~timing, nrow=1, scales="free_y")+
  # Add group Means and SDs from timing_group
  geom_point(data = aucgroup,
             aes(x = Learning, y = Meanpeak, color=Learning),
             size = 3,
             inherit.aes = FALSE) +
  geom_errorbar(data = aucgroup,
                aes(x = Learning, ymin = Meanpeak - stdpeak, ymax = Meanpeak + stdpeak, color=Learning),
                width = 0.1,
                inherit.aes = FALSE) +
  geom_text(data = t_labels, aes(x = 1.5, y = max(datgroupauc$peak_amp+0.5), label = label), inherit.aes = FALSE)+ ###THIS IS FOR ANNOTATION OF P-VAL
  
  scale_color_manual(name = "Learning", values = c("Early" = "#ff5cab", "Late" = "#8e1f63")) +
  scale_fill_manual(name = "Learning", values = c("Early" = "#ff5cab", "Late" = "#8e1f63"))+  theme_classic() +
  theme(
    strip.background = element_blank(),
    legend.position="none"
  )
p2
