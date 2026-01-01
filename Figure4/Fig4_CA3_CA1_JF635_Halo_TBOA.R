library(ggplot2)
library(dplyr)
library(plotrix)
library(zoo)
library(stringr)
library(purrr)
library(broom)
library(tidyr)

dat=read.csv("/Volumes/Nikki_black/Haloscripts/Figure4/Fig4_CA3_CA1_JF635_Halo_TBOA_sourcedata.csv")

datgroup<- group_by(dat, pulse, time, Sensor, drug, animal, slice, roi) %>%
  #filter(roi==6)%>%
  summarise(Averagemaskdff=mean(maskdff))%>%
  dplyr::filter(Averagemaskdff!=0) %>%
  group_by(pulse, time, Sensor, drug)%>%
  summarise(stdev= std.error(Averagemaskdff),Average=mean(Averagemaskdff))%>%
  group_by(pulse, Sensor, drug) %>%
  mutate( norm_Average=Average/max(Average), norm_stdev=stdev/max(Average))

datgroupbyslice<- group_by(dat, pulse, time, Sensor, drug, animal, slice, roi) %>%
  #filter(roi==6)%>%
  summarise(Averagemaskdff=mean(maskdff))

##### Summary plot #####
datgroup$pulse=factor(datgroup$pulse)
datgroup$Sensor=factor(datgroup$Sensor, levels=c("V2.6-JF635", "GCaMP6s"))
datgroup$drug <- factor(datgroup$drug, levels = c("no drug", "DMSO", "TBOA"))

pulsetofilter=20
timeoffset=3

ggplot(dplyr::filter(datgroup, pulse %in% pulsetofilter, drug %in% c("DMSO", "TBOA"), Sensor=="GCaMP6s"), aes(x=time-timeoffset, y=Average)) +
  geom_line(aes(color=interaction(Sensor, drug), linetype=drug))+
  geom_ribbon(aes(x=time-timeoffset, ymin=(Average-stdev), ymax=(Average+stdev), fill=interaction(Sensor, drug)), alpha=0.2,  colour=NA)+
  #facet_grid(Sensor~pulse, scales="free_y")+
  facet_grid(Sensor~pulse)+
  xlab("Time (s)") + ylab(expression(Delta * F / F[0]))+ 
  xlim(-0.5, 5)+
  theme_classic()+
  scale_colour_manual(
    values = c(
      "GCaMP6s.DMSO" = "forestgreen",
      "V2.6-JF635.DMSO" = "magenta",
      "GCaMP6s.TBOA" = "grey40",
      "V2.6-JF635.TBOA" = "grey40"
    )
  ) +
  scale_fill_manual(
    values = c(
      "GCaMP6s.DMSO" = "forestgreen",
      "V2.6-JF635.DMSO" = "magenta",
      "GCaMP6s.TBOA" = "grey70",
      "V2.6-JF635.TBOA" = "grey70"
    )
  )+
  theme(axis.text.x=element_text(size=12), axis.text.y=element_text(size=15),
        axis.title.x=element_text(size=15), axis.title.y=element_text(size=15),
        title=element_text(size=15), legend.text=element_text(size=15), legend.title=element_blank())
ggsave("plots/CA3_CA1_20p.pdf", width = 5.2, height =6, dpi=300)

####### plot tau and peaks #######
peaktable=read.csv("~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/CA3CA1JF635/CA3_CA1_allpulse_peaktable.csv")
tautable=read.csv("~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/CA3CA1JF635/CA3_CA1_allpulse_tautable.csv")
### WRANGLE PEAK DATA ###########
datpeak_group<-group_by(peaktable, Sensor, drug, pulse) %>%
  summarise(meanPeak=mean(PeakAveragemaskdff), stdPeak=sd(PeakAveragemaskdff)) %>%
  dplyr::filter(drug %in% c("DMSO", "TBOA")) %>%
  mutate(
    drug = recode(drug, "DMSO" = "Vehicle"),
    drug = factor(drug, levels = c("Vehicle", "TBOA"))
  )
peaktable <- peaktable %>%
  dplyr::filter(drug %in% c("DMSO", "TBOA")) %>%
  mutate(
    drug = recode(drug, "DMSO" = "Vehicle")
  ) %>%
  mutate(
    drug = factor(drug, levels = c("Vehicle", "TBOA")),
    pair_id = interaction(animal, slice, roi, drop = TRUE)  # add pair_id for grouping
  )

peaktable$Sensor <- factor(peaktable$Sensor, levels = c("V2.6-JF635", "GCaMP6s"))
datpeak_group$Sensor <- factor(datpeak_group$Sensor, levels = c("V2.6-JF635", "GCaMP6s"))
### WRANGLE TAU DATA ##############
tautable_group<-group_by(tautable, Sensor, drug, pulse) %>%
  dplyr::filter(drug %in% c("DMSO", "TBOA")) %>%
  summarise(meanPeak=mean(thalf), stdPeak=sd(thalf)) %>%
  mutate(
    drug = recode(drug, "DMSO" = "Vehicle"),
    drug = factor(drug, levels = c("Vehicle", "TBOA"))
  )

tautable <- tautable %>%
  dplyr::filter(drug %in% c("DMSO", "TBOA")) %>%
  mutate(
    drug = factor(recode(drug, "DMSO" = "Vehicle"), levels = c("Vehicle", "TBOA")),
    pair_id = interaction(animal, slice, roi, drop = TRUE)
  )
tautable$Sensor <- factor(tautable$Sensor, levels = c("V2.6-JF635", "GCaMP6s"))
tautable_group$Sensor <- factor(tautable_group$Sensor, levels = c("V2.6-JF635", "GCaMP6s"))

###################################

drugtokeep=c("Vehicle", "TBOA")
ggplot(peaktable %>% dplyr::filter(drug %in% c("Vehicle", "TBOA")),
       aes(x = drug, y = PeakAveragemaskdff, group = pair_id)) +
  facet_grid(Sensor ~ pulse, scales = "free_y") +
  geom_point(color = "grey70", fill="white", size = 2, shape=21) +
  geom_line(color = "grey70", alpha = 0.5) +
  geom_point(data = dplyr::filter(datpeak_group, drug %in% drugtokeep),
             aes(x = drug, y = meanPeak, color = Sensor),
             size = 3, inherit.aes=FALSE,
             position = position_dodge(width = 0.3)) +
  
  # Error bars for std from datpeak_group
  geom_errorbar(data = dplyr::filter(datpeak_group, drug %in% drugtokeep),
                aes(x = drug, ymin = meanPeak - stdPeak, ymax = meanPeak + stdPeak, color = Sensor),
                width = 0.1,inherit.aes=FALSE,
                position = position_dodge(width = 0.3)) +
  
  scale_colour_manual(values = c("V2.6-JF635" = "#c8307e", "GCaMP6s" = "#6cbd59")) +
  
  stat_compare_means(
    method = "t.test",
    paired = TRUE,
    comparisons = list(c("Vehicle", "TBOA")),
    label = "p.format"
  ) +
  
  theme_classic() +
  theme(
    axis.title.y = element_text(size = 20),
    axis.title.x = element_text(size = 15),
    axis.text.y = element_text(size = 12, colour = "black"),
    axis.text.x = element_text(size = 15, colour = "black", angle = 90),
    strip.text = element_text(size = 12),
    legend.position="none"
  )
ggsave("~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/CA3CA1JF635/peakdff_5p_20p_greycircle.pdf", width = 4, height = 5, dpi=300)
####################
ggplot(tautable %>% dplyr::filter(drug %in% drugtokeep),
       aes(x = drug, y = thalf, group = pair_id)) +
  facet_grid(Sensor ~ pulse, scales = "free_y") +
  geom_point(color = "grey70", fill="white", size = 2, shape=21) +
  geom_line(color = "grey70", alpha = 0.5) +
  geom_point(data = dplyr::filter(tautable_group, drug %in% drugtokeep),
             aes(x = drug, y = meanPeak, color = Sensor),
             size = 3, inherit.aes=FALSE,
             position = position_dodge(width = 0.3)) +
  
  # Error bars for std from datpeak_group
  geom_errorbar(data = dplyr::filter(tautable_group, drug %in% drugtokeep),
                aes(x = drug, ymin = meanPeak - stdPeak, ymax = meanPeak + stdPeak, color = Sensor),
                width = 0.1,inherit.aes=FALSE,
                position = position_dodge(width = 0.3)) +
  
  scale_colour_manual(values = c("V2.6-JF635" = "#c8307e", "GCaMP6s" = "#6cbd59")) +
  
  
  stat_compare_means(
    method = "t.test",
    paired = TRUE,
    comparisons = list(c("Vehicle", "TBOA")),
    label = "p.format"
  ) +
  
  theme_classic() +
  theme(
    axis.title.y = element_text(size = 20),
    axis.title.x = element_text(size = 15),
    axis.text.y = element_text(size = 12, colour = "black"),
    axis.text.x = element_text(size = 15, colour = "black", angle = 90),
    strip.text = element_text(size = 12),
    legend.position="none"
  )
ggsave("~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/CA3CA1JF635/thalf_5p_20p_greycircle.pdf", width = 4, height = 5, dpi=300)


dat_filtered <- tautable %>% dplyr::filter(drug %in% drugtokeep, pulse==5, Sensor=="V2.6-JF635")

test <- dat_filtered%>%
  ungroup()  # remove grouping if any
library(rstatix)

t_res <- pairwise_t_test(
  data = test,
  paired = TRUE,
  id = "pair_id", 
  formula = thalf ~ drug,
  #p.adjust.method = "holm"
)
t_res

