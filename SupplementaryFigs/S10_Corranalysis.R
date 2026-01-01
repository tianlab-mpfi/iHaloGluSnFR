library(ggplot2)
library(dplyr)
library(plotrix)
library(zoo)
library(stringr)
library(tidyr)

dat=read.csv("~/Documents/GS_Halo/2508_2phalo/JF585_CA3CA1/250815_JF585/LT585L/images/fordff/slice2roi2d/5pulserect_2/slice2_roi2d_boutondffs_5pulse_iterate0to75_trace.csv")
cor_results=dat %>%
  group_by(curr_ring_dil) %>%
  summarise(
    cor_test = list(cor.test(wholemaskgreen, wholemaskred, method = "pearson")),
    .groups = "drop"
  ) %>%
  mutate(
    r = sapply(cor_test, function(x) x$estimate),
    p = sapply(cor_test, function(x) x$p.value)
  ) %>%
  select(curr_ring_dil, r, p)


ggplot(cor_results, aes(x=curr_ring_dil*0.1188, y=-log10(p))) +
  geom_line()+
  geom_point()+
  xlab("Ring dilation (µm)")+
  ylab(expression(-log[10](p)))+
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
  geom_hline(yintercept = -log10(0.01), linetype = "dashed", color = "blue") +
  theme_classic()
ggsave('~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/JF585_CA3CA1/suppfig/slice2roi2d_boutonplot_correlation_5p_iteration_trace.pdf', width = 4, height =3, dpi=300)


ggplot(cor_results, aes(x=curr_ring_dil*0.1188, y=r)) +
  geom_line()+
  geom_point()+
  xlab("Ring dilation (µm)")+
  ylab("corr estimate")+
  theme_classic()
ggsave('~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/JF585_CA3CA1/suppfig/slice2roi2d_boutonplot_correlation_5p_iteration_tracecorr.pdf', width = 4, height =3, dpi=300)

#### This section is plotting correlation plots for individual ring dilations
dat2=filter(dat, curr_ring_dil==10)

corresults=cor.test(dat2$wholemaskgreen, dat2$wholemaskred, method = "pearson")

# Build annotation label
label_text=paste0("r = ", round(corresults$estimate, 2),
                  ", p = ", signif(corresults$p.value, 3))


ggplot(dat2, aes(x=wholemaskgreen, wholemaskred))+
  geom_point()+
  geom_smooth(method="lm", se=TRUE, color="4B81C3") +
  theme_classic()+
  xlab(expression("GCaMP " * Delta~F/F[0]))+
  ylab(expression("iHaloGlu " * Delta~F/F[0]))+
  annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.5,
           label = label_text,
           size = 4, color = "black") +
  ylim(0, 1)+
  theme(
    axis.title.y = element_text(size = 12),
    axis.title.x = element_text(size = 12),
    axis.text.y = element_text(size = 12, colour = "black"),
    axis.text.x = element_text(size = 12, colour = "black"),
    strip.text = element_text(size = 12)
  )
ggsave('~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/JF585_CA3CA1/suppfig/slice2roi2d_boutonplot_correlation_5p_ring75.pdf', width = 4, height =3, dpi=300)



