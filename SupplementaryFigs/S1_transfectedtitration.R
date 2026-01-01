library(ggplot2)
library(dplyr)
library(tidyr)

library(drc)

titrationfxnfixedhills<-function(dat, minconc=0.1) {
  mycurve <- drm(dat$df.f ~ dat$conc_um, fct = LL.4(fixed = c(-1, 0, NA, NA)) )
  #mycurve <- drm(dat$df.f ~ dat$conc_um, fct = LL.5(fixed = c(-1, 0, NA, NA, 1)) )
  #mycurve <- drm(dat$df.f ~ dat$conc_um, fct = LL.4() )
  summary(mycurve)
  maxconc <- max(dat$conc_um, na.rm=TRUE)
  newdata<- expand.grid(conc_um=exp(seq(log(minconc/2), log(maxconc*2), length=maxconc*2)))
  pm <- predict(mycurve, newdata, interval = "confidence")
  newdata$p <- pm[,1]
  newdata$pmin <- pm[,2]
  newdata$pmax <- pm[,3]
  return(list(newdata, mycurve))
}

dat=read.csv('230920_allvariantstotitration.csv')

out1=titrationfxnfixedhills(filter(dat, Sample=="V2.6 (A07)"), minconc=0.05)
newdata1=out1[[1]] 
mycurve1=out1[[2]]
summary(mycurve1)

out2=titrationfxnfixedhills(filter(dat, Sample=="V2.7 184V"), minconc=0.05)
newdata2=out2[[1]] 
mycurve2=out2[[2]]
summary(mycurve2)

out3=titrationfxnfixedhills(filter(dat, Sample=="V2.7 (B09)"), minconc=0.05)
newdata3=out3[[1]] 
mycurve3=out3[[2]]
summary(mycurve3)

out4=titrationfxnfixedhills(filter(dat, Sample=="V2.6 184V"), minconc=0.64)
newdata4=out4[[1]] 
mycurve4=out4[[2]]
summary(mycurve4)

out5=titrationfxnfixedhills(filter(dat, Sample=="V2"), minconc=0.05)
newdata5=out5[[1]] 
mycurve5=out5[[2]]
summary(mycurve5)

out6=titrationfxnfixedhills(filter(dat, Sample=="V0"), minconc=0.05)
newdata6=out6[[1]] 
mycurve6=out6[[2]]
summary(mycurve6)

out7=titrationfxnfixedhills(filter(dat, Sample=="V1"), minconc=0.05)
newdata7=out7[[1]] 
mycurve7=out7[[2]]
summary(mycurve7)

out8=titrationfxnfixedhills(filter(dat, Sample=="V2-GPI"), minconc=0.05)
newdata8=out8[[1]] 
mycurve8=out8[[2]]
summary(mycurve8)



ggplot(newdata1, aes(x=conc_um, y=p, color="V2.6")) + 
  #geom_line(size=1)+
  #geom_ribbon(data=newdata1, aes(x=conc_um, ymin=pmin, ymax=pmax,), alpha=0.1)+
  #geom_line(data=newdata2, aes(x=conc_um, y=p,  color="V2.7 184V"))+
  #geom_line(data=newdata3, aes(x=conc_um, y=p,  color="V2.7"), size=1)+
  #geom_line(data=newdata4, aes(x=conc_um, y=p,  color="V2.6 184V"))+
  geom_line(data=newdata5, aes(x=conc_um, y=p,  color="V2"), size=1)+
  geom_line(data=newdata6, aes(x=conc_um, y=p,  color="V0"), size=1)+
  geom_line(data=newdata7, aes(x=conc_um, y=p,  color="V1"), size=1)+
  #geom_ribbon(data=newdata2, aes(x=conc_um, ymin=pmin, ymax=pmax), alpha=0.1)+
  #geom_ribbon(data=newdata4, aes(x=conc_um, ymin=pmin, ymax=pmax), alpha=0.1)+
  #geom_point(filter(dat, Sample=="V2.6 (A07)"), mapping=aes(x=conc_um, y=df.f, color="V2.6"),size=1)+
  #geom_point(filter(dat, Sample=="V2.7 184V"), mapping=aes(x=conc_um, y=df.f, color="V2.7 184V"), size=0.5)+
  #geom_point(filter(dat, Sample=="V2.7 (B09)"), mapping=aes(x=conc_um, y=df.f, color="V2.7"), size=1)+
  #geom_point(filter(dat, Sample=="V2.6 184V"), mapping=aes(x=conc_um, y=df.f, color="V2.6 184V"), size=0.5)+
  geom_point(filter(dat, Sample=="V2"), mapping=aes(x=conc_um, y=df.f, color="V2"), size=1)+
  geom_point(filter(dat, Sample=="V0"), mapping=aes(x=conc_um, y=df.f, color="V0"), size=1)+
  geom_point(filter(dat, Sample=="V1"), mapping=aes(x=conc_um, y=df.f, color="V1"), size=1)+
  scale_x_log10()+
  #scale_y_continuous(limits = c(0, 55),
  #                   breaks = seq(0,55,10))  +
  xlab("Glutamate (μM)") + ylab(expression(Delta~F/F[0])) + 
  theme_classic()+
  theme(axis.text.x=element_text(size=15), axis.text.y=element_text(size=15),
        axis.title.x=element_text(size=18), axis.title.y=element_text(size=15),
        title=element_text(size=15), legend.text=element_text(size=15), legend.title=element_blank())
ggsave('~/Documents/GS_Halo/MANUSCRIPT_PREP/FIGURE1/librarysupp/PDGFRround1_variants_titration.pdf', width = 5.37, height = 4, dpi=300)
#ggsave('230920_allvariantstitrate.png', dpi=300)

ggplot(newdata1, aes(x=conc_um, y=p, color="V2.6")) + 
  geom_line(size=1)+
  #geom_ribbon(data=newdata1, aes(x=conc_um, ymin=pmin, ymax=pmax,), alpha=0.1)+
  #geom_line(data=newdata2, aes(x=conc_um, y=p,  color="V2.7 184V"))+
  geom_line(data=newdata3, aes(x=conc_um, y=p,  color="V2.7"), size=1)+
  #geom_line(data=newdata4, aes(x=conc_um, y=p,  color="V2.6 184V"))+
  #geom_line(data=newdata5, aes(x=conc_um, y=p,  color="V2"), size=1)+
  geom_line(data=newdata8, aes(x=conc_um, y=p,  color="V2"), size=1)+
  #geom_line(data=newdata6, aes(x=conc_um, y=p,  color="V0"), size=1)+
  #geom_line(data=newdata7, aes(x=conc_um, y=p,  color="V1"), size=1)+
  #geom_ribbon(data=newdata2, aes(x=conc_um, ymin=pmin, ymax=pmax), alpha=0.1)+
  #geom_ribbon(data=newdata4, aes(x=conc_um, ymin=pmin, ymax=pmax), alpha=0.1)+
  geom_point(filter(dat, Sample=="V2.6 (A07)"), mapping=aes(x=conc_um, y=df.f, color="V2.6"),size=1)+
  #geom_point(filter(dat, Sample=="V2.7 184V"), mapping=aes(x=conc_um, y=df.f, color="V2.7 184V"), size=0.5)+
  geom_point(filter(dat, Sample=="V2.7 (B09)"), mapping=aes(x=conc_um, y=df.f, color="V2.7"), size=1)+
  #geom_point(filter(dat, Sample=="V2.6 184V"), mapping=aes(x=conc_um, y=df.f, color="V2.6 184V"), size=0.5)+
  geom_point(filter(dat, Sample=="V2-GPI"), mapping=aes(x=conc_um, y=df.f, color="V2"), size=1)+
  #geom_point(filter(dat, Sample=="V2"), mapping=aes(x=conc_um, y=df.f, color="V2"), size=1)+
  #geom_point(filter(dat, Sample=="V0"), mapping=aes(x=conc_um, y=df.f, color="V0"), size=0.5)+
  #geom_point(filter(dat, Sample=="V1"), mapping=aes(x=conc_um, y=df.f, color="V1"), size=1)+
  scale_x_log10()+
  #scale_y_continuous(limits = c(0, 55),
  #                   breaks = seq(0,55,10))  +
  xlab("Glutamate (μM)") + ylab(expression(Delta~F/F[0])) + 
  theme_classic()+
  theme(axis.text.x=element_text(size=15), axis.text.y=element_text(size=15),
        axis.title.x=element_text(size=18), axis.title.y=element_text(size=15),
        title=element_text(size=15), legend.text=element_text(size=15), legend.title=element_blank())
#ggsave('230920_allvariantstitrate.png', dpi=300)
ggsave('~/Documents/GS_Halo/MANUSCRIPT_PREP/FIGURE1/librarysupp/GPIround2_variants_titration.pdf', width = 5.37, height = 4, dpi=300)


ggplot(newdata1, aes(x=conc_um, y=p, color="V2.6")) + 
  #geom_line(size=1)+
  #geom_ribbon(data=newdata1, aes(x=conc_um, ymin=pmin, ymax=pmax,), alpha=0.1)+
  geom_line(data=newdata2, aes(x=conc_um, y=p,  color="V2.7 180V"), size=1)+
  geom_line(data=newdata3, aes(x=conc_um, y=p,  color="V2.7"), size=1)+
  #geom_line(data=newdata4, aes(x=conc_um, y=p,  color="V2.6 184V"))+
  #geom_line(data=newdata5, aes(x=conc_um, y=p,  color="V2"), size=1)+
  #geom_line(data=newdata8, aes(x=conc_um, y=p,  color="V2"), size=1)+
  #geom_line(data=newdata6, aes(x=conc_um, y=p,  color="V0"), size=1)+
  #geom_line(data=newdata7, aes(x=conc_um, y=p,  color="V1"), size=1)+
  #geom_ribbon(data=newdata2, aes(x=conc_um, ymin=pmin, ymax=pmax), alpha=0.1)+
  #geom_ribbon(data=newdata4, aes(x=conc_um, ymin=pmin, ymax=pmax), alpha=0.1)+
  #geom_point(filter(dat, Sample=="V2.6 (A07)"), mapping=aes(x=conc_um, y=df.f, color="V2.6"),size=1)+
  geom_point(filter(dat, Sample=="V2.7 184V"), mapping=aes(x=conc_um, y=df.f, color="V2.7 180V"), size=1)+
  geom_point(filter(dat, Sample=="V2.7 (B09)"), mapping=aes(x=conc_um, y=df.f, color="V2.7"), size=1)+
  #geom_point(filter(dat, Sample=="V2.6 184V"), mapping=aes(x=conc_um, y=df.f, color="V2.6 184V"), size=0.5)+
  #geom_point(filter(dat, Sample=="V2-GPI"), mapping=aes(x=conc_um, y=df.f, color="V2"), size=1)+
  #geom_point(filter(dat, Sample=="V2"), mapping=aes(x=conc_um, y=df.f, color="V2"), size=1)+
  #geom_point(filter(dat, Sample=="V0"), mapping=aes(x=conc_um, y=df.f, color="V0"), size=0.5)+
  #geom_point(filter(dat, Sample=="V1"), mapping=aes(x=conc_um, y=df.f, color="V1"), size=1)+
  scale_x_log10()+
  #scale_y_continuous(limits = c(0, 55),
  #                   breaks = seq(0,55,10))  +
  xlab("Glutamate (μM)") + ylab(expression(Delta~F/F[0])) + 
  theme_classic()+
  theme(axis.text.x=element_text(size=15), axis.text.y=element_text(size=15),
        axis.title.x=element_text(size=18), axis.title.y=element_text(size=15),
        title=element_text(size=15), legend.text=element_text(size=15), legend.title=element_blank())
#ggsave('230920_allvariantstitrate.png', dpi=300)
ggsave('~/Documents/GS_Halo/MANUSCRIPT_PREP/FIGURE1/librarysupp/V27,180V_titration.pdf', width = 5.37, height = 4, dpi=300)





